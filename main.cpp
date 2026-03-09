#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <openssl/evp.h>
#include <openssl/rand.h>
#include <openssl/sha.h>

namespace fs = std::filesystem;

struct ChunkStats {
    size_t index = 0;
    size_t start = 0;
    size_t length = 0;
    uint64_t a = 0, c = 0, g = 0, t = 0, n = 0;
    double gc_percent = 0.0;
};

static std::mutex g_print_mutex;

std::string to_hex(const unsigned char* data, size_t len) {
    std::ostringstream oss;
    for (size_t i = 0; i < len; ++i) {
        oss << std::hex << std::setw(2) << std::setfill('0')
            << static_cast<int>(data[i]);
    }
    return oss.str();
}

bool read_fasta_sequence(const std::string& fasta_path, std::string& out_seq) {
    std::ifstream in(fasta_path);
    if (!in) {
        std::cerr << "Failed to open FASTA: " << fasta_path << "\n";
        return false;
    }

    out_seq.clear();
    std::string line;
    out_seq.reserve(512ULL * 1024ULL * 1024ULL); // reserve some space

    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') continue; // FASTA header

        for (char ch : line) {
            char u = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
            switch (u) {
                case 'A':
                case 'C':
                case 'G':
                case 'T':
                case 'N':
                    out_seq.push_back(u);
                    break;
                default:
                    // ignore ambiguous or unexpected characters
                    break;
            }
        }
    }

    return true;
}

std::array<unsigned char, 32> sha256_key_from_passphrase(const std::string& passphrase) {
    std::array<unsigned char, 32> key{};
    SHA256(reinterpret_cast<const unsigned char*>(passphrase.data()),
           passphrase.size(),
           key.data());
    return key;
}

bool aes256_ctr_encrypt(const unsigned char* plaintext,
                        int plaintext_len,
                        const unsigned char* key,
                        const unsigned char* iv,
                        std::vector<unsigned char>& ciphertext) {
    ciphertext.resize(static_cast<size_t>(plaintext_len) + EVP_MAX_BLOCK_LENGTH);

    EVP_CIPHER_CTX* ctx = EVP_CIPHER_CTX_new();
    if (!ctx) return false;

    int len = 0;
    int ciphertext_len = 0;

    bool ok = EVP_EncryptInit_ex(ctx, EVP_aes_256_ctr(), nullptr, key, iv) == 1 &&
              EVP_EncryptUpdate(ctx,
                                ciphertext.data(),
                                &len,
                                plaintext,
                                plaintext_len) == 1;

    ciphertext_len = len;

    if (ok) {
        ok = EVP_EncryptFinal_ex(ctx, ciphertext.data() + len, &len) == 1;
        ciphertext_len += len;
    }

    EVP_CIPHER_CTX_free(ctx);

    if (!ok) return false;
    ciphertext.resize(static_cast<size_t>(ciphertext_len));
    return true;
}

ChunkStats analyze_chunk(const std::string& seq, size_t index, size_t start, size_t len) {
    ChunkStats stats;
    stats.index = index;
    stats.start = start;
    stats.length = len;

    for (size_t i = start; i < start + len; ++i) {
        switch (seq[i]) {
            case 'A': ++stats.a; break;
            case 'C': ++stats.c; break;
            case 'G': ++stats.g; break;
            case 'T': ++stats.t; break;
            default:  ++stats.n; break;
        }
    }

    const double gc = static_cast<double>(stats.g + stats.c);
    const double atgcn = static_cast<double>(stats.a + stats.c + stats.g + stats.t + stats.n);
    stats.gc_percent = (atgcn > 0.0) ? (100.0 * gc / atgcn) : 0.0;

    return stats;
}

bool write_binary_file(const fs::path& path, const std::vector<unsigned char>& data) {
    std::ofstream out(path, std::ios::binary);
    if (!out) return false;
    out.write(reinterpret_cast<const char*>(data.data()),
              static_cast<std::streamsize>(data.size()));
    return static_cast<bool>(out);
}

bool write_text_file(const fs::path& path, const std::string& text) {
    std::ofstream out(path);
    if (!out) return false;
    out << text;
    return static_cast<bool>(out);
}

int main(int argc, char* argv[]) {
    if (argc < 4) {
        std::cerr
            << "Usage:\n"
            << "  " << argv[0] << " <genome.fna> <output_dir> <passphrase> [chunk_size_mb] [threads]\n\n"
            << "Example:\n"
            << "  " << argv[0] << " GCF_000001405.40_GRCh38.p14_genomic.fna out mysecret 16 8\n";
        return 1;
    }

    const std::string fasta_path = argv[1];
    const fs::path output_dir = argv[2];
    const std::string passphrase = argv[3];

    const size_t chunk_size_mb = (argc >= 5) ? std::stoull(argv[4]) : 16;
    const size_t chunk_size = chunk_size_mb * 1024ULL * 1024ULL;

    size_t num_threads = (argc >= 6) ? std::stoull(argv[5]) : std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 4;

    fs::create_directories(output_dir);

    std::cout << "Reading FASTA...\n";
    std::string genome;
    if (!read_fasta_sequence(fasta_path, genome)) {
        return 1;
    }

    std::cout << "Loaded sequence length: " << genome.size() << " bases\n";

    const size_t total_chunks = (genome.size() + chunk_size - 1) / chunk_size;
    std::cout << "Chunk size: " << chunk_size_mb << " MB\n";
    std::cout << "Total chunks: " << total_chunks << "\n";
    std::cout << "Threads: " << num_threads << "\n";

    auto key = sha256_key_from_passphrase(passphrase);

    std::vector<ChunkStats> all_stats(total_chunks);
    std::atomic<size_t> next_chunk{0};

    auto worker = [&](size_t worker_id) {
        while (true) {
            size_t idx = next_chunk.fetch_add(1);
            if (idx >= total_chunks) break;

            const size_t start = idx * chunk_size;
            const size_t len = std::min(chunk_size, genome.size() - start);

            ChunkStats stats = analyze_chunk(genome, idx, start, len);

            // Unique IV per chunk
            std::array<unsigned char, 16> iv{};
            if (RAND_bytes(iv.data(), static_cast<int>(iv.size())) != 1) {
                std::lock_guard<std::mutex> lock(g_print_mutex);
                std::cerr << "RAND_bytes failed for chunk " << idx << "\n";
                continue;
            }

            std::vector<unsigned char> encrypted;
            if (!aes256_ctr_encrypt(
                    reinterpret_cast<const unsigned char*>(genome.data() + start),
                    static_cast<int>(len),
                    key.data(),
                    iv.data(),
                    encrypted)) {
                std::lock_guard<std::mutex> lock(g_print_mutex);
                std::cerr << "Encryption failed for chunk " << idx << "\n";
                continue;
            }

            fs::path enc_path = output_dir / ("chunk_" + std::to_string(idx) + ".bin");
            fs::path meta_path = output_dir / ("chunk_" + std::to_string(idx) + ".meta.txt");

            std::vector<unsigned char> payload;
            payload.reserve(iv.size() + encrypted.size());
            payload.insert(payload.end(), iv.begin(), iv.end());
            payload.insert(payload.end(), encrypted.begin(), encrypted.end());

            if (!write_binary_file(enc_path, payload)) {
                std::lock_guard<std::mutex> lock(g_print_mutex);
                std::cerr << "Failed writing " << enc_path << "\n";
                continue;
            }

            std::ostringstream meta;
            meta << "chunk_index=" << stats.index << "\n"
                 << "start=" << stats.start << "\n"
                 << "length=" << stats.length << "\n"
                 << "A=" << stats.a << "\n"
                 << "C=" << stats.c << "\n"
                 << "G=" << stats.g << "\n"
                 << "T=" << stats.t << "\n"
                 << "N=" << stats.n << "\n"
                 << "GC_percent=" << std::fixed << std::setprecision(4) << stats.gc_percent << "\n"
                 << "IV_hex=" << to_hex(iv.data(), iv.size()) << "\n";

            if (!write_text_file(meta_path, meta.str())) {
                std::lock_guard<std::mutex> lock(g_print_mutex);
                std::cerr << "Failed writing " << meta_path << "\n";
                continue;
            }

            all_stats[idx] = stats;

            {
                std::lock_guard<std::mutex> lock(g_print_mutex);
                std::cout << "[worker " << worker_id << "] finished chunk " << idx
                          << " len=" << len
                          << " GC=" << std::fixed << std::setprecision(2)
                          << stats.gc_percent << "%\n";
            }
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(num_threads);
    for (size_t i = 0; i < num_threads; ++i) {
        pool.emplace_back(worker, i);
    }
    for (auto& t : pool) {
        t.join();
    }

    // Summary report
    uint64_t totalA = 0, totalC = 0, totalG = 0, totalT = 0, totalN = 0;
    for (const auto& s : all_stats) {
        totalA += s.a;
        totalC += s.c;
        totalG += s.g;
        totalT += s.t;
        totalN += s.n;
    }

    const double totalBases = static_cast<double>(totalA + totalC + totalG + totalT + totalN);
    const double totalGC = (totalBases > 0.0)
        ? 100.0 * static_cast<double>(totalC + totalG) / totalBases
        : 0.0;

    std::ostringstream report;
    report << "Genome parse/encrypt summary\n"
           << "input=" << fasta_path << "\n"
           << "total_chunks=" << total_chunks << "\n"
           << "threads=" << num_threads << "\n"
           << "total_bases=" << static_cast<uint64_t>(totalBases) << "\n"
           << "A=" << totalA << "\n"
           << "C=" << totalC << "\n"
           << "G=" << totalG << "\n"
           << "T=" << totalT << "\n"
           << "N=" << totalN << "\n"
           << "GC_percent=" << std::fixed << std::setprecision(4) << totalGC << "\n";

    fs::path report_path = output_dir / "summary.txt";
    if (!write_text_file(report_path, report.str())) {
        std::cerr << "Failed to write summary report\n";
        return 1;
    }

    std::cout << "\nDone.\nSummary written to: " << report_path << "\n";
    return 0;
}
