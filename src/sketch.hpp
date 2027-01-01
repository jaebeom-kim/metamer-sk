// FracMinHash sketch of metamers. The hash is computed on the AA key ONLY
// (co-sampling across diverged genomes; readme challenge 2); the codon
// backing is carried as payload. The default stores one canonical backing;
// optional multi mode retains every distinct backing for each sampled key.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>
#include "extract.hpp"
#include "fasta.hpp"
#include "openmp_compat.hpp"

namespace msk {

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

struct Sketch {
    int k = 9;
    uint64_t scaled = 200;
    uint64_t total_nt = 0;           // summed CDS length (abundance weighting)
    std::vector<uint64_t> keys;      // sorted
    std::vector<uint32_t> backings;  // flattened 27-bit payloads
    std::vector<uint32_t> offsets;   // backing range for key i: [offsets[i], offsets[i+1])
    bool multi = false;

    static constexpr uint64_t MAGIC = 0x4D534B3453ULL;  // "MSK4S"

    void save(const std::string& path) const {
        FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) throw std::runtime_error("cannot write " + path);
        uint64_t hdr[7] = {MAGIC, static_cast<uint64_t>(k), scaled,
                           total_nt, keys.size(), backings.size(), multi ? 1ULL : 0ULL};
        bool ok = std::fwrite(hdr, 8, 7, f) == 7
            && std::fwrite(keys.data(), 8, keys.size(), f) == keys.size()
            && std::fwrite(offsets.data(), 4, offsets.size(), f) == offsets.size()
            && std::fwrite(backings.data(), 4, backings.size(), f) == backings.size();
        ok = (std::fclose(f) == 0) && ok;
        if (!ok) throw std::runtime_error("short write to " + path);
    }

    static Sketch load(const std::string& path) {
        std::unique_ptr<FILE, decltype(&std::fclose)> f(std::fopen(path.c_str(), "rb"),
                                                       &std::fclose);
        if (!f) throw std::runtime_error("cannot read " + path);
        uint64_t hdr[7];
        if (std::fread(hdr, 8, 7, f.get()) != 7 || hdr[0] != MAGIC)
            throw std::runtime_error("bad sketch file " + path);
        Sketch s;
        s.k = static_cast<int>(hdr[1]);
        s.scaled = hdr[2];
        s.total_nt = hdr[3];
        s.multi = hdr[6] != 0;
        s.keys.resize(hdr[4]);
        s.offsets.resize(s.keys.size() + 1);
        s.backings.resize(hdr[5]);
        if (std::fread(s.keys.data(), 8, s.keys.size(), f.get()) != s.keys.size() ||
            std::fread(s.offsets.data(), 4, s.offsets.size(), f.get()) != s.offsets.size() ||
            std::fread(s.backings.data(), 4, s.backings.size(), f.get()) != s.backings.size())
            throw std::runtime_error("truncated sketch file " + path);
        if (s.offsets.empty() || s.offsets.front() != 0 ||
            s.offsets.back() != s.backings.size())
            throw std::runtime_error("invalid backing offsets in " + path);
        return s;
    }
};

namespace detail {

template <bool KeepAll>
Sketch sketch_cds_impl(const std::string& fasta_path, int k, uint64_t scaled, int threads) {
    const uint64_t thresh = (scaled <= 1) ? ~0ULL : ~0ULL / scaled;
    using KeyBacking = std::conditional_t<KeepAll, std::vector<uint32_t>, uint32_t>;
    std::unordered_map<uint64_t, KeyBacking> by_key;
    auto add = [&](uint64_t key, uint32_t backing) {
        if constexpr (KeepAll) {
            auto& variants = by_key[key];
            if (std::find(variants.begin(), variants.end(), backing) == variants.end())
                variants.push_back(backing);
        } else {
            auto [it, inserted] = by_key.try_emplace(key, backing);
            if (!inserted) it->second = std::min(it->second, backing);
        }
    };
    auto scan = [&](const std::string& seq, auto&& emit) {
        scan_cds(seq, k, [&](uint64_t key, uint64_t backing) {
            if (splitmix64(key) <= thresh)
                emit(key, static_cast<uint32_t>(backing));
        });
    };

    Sketch s;
    s.k = k;
    s.scaled = scaled;
    s.multi = KeepAll;
#ifndef _OPENMP
    threads = 1;
#endif
    if (threads <= 1) {
        read_fasta(fasta_path, [&](const std::string&, const std::string& seq) {
            s.total_nt += seq.size();
            scan(seq, add);
        });
    } else {
        // Buffer sampled records from one batch, then merge into a single
        // map. Minimum and union both give the same result in any order.
        read_fasta_batches(fasta_path, [&](const std::vector<std::string>& seqs) {
            struct Block {
                std::vector<std::pair<uint64_t, uint32_t>> sampled;
                uint64_t total_nt = 0;
                std::exception_ptr error;
            };
            constexpr size_t records_per_block = 16;
            const size_t blocks = (seqs.size() + records_per_block - 1) / records_per_block;
            const int workers = std::min(threads, static_cast<int>(blocks));
            std::vector<Block> batch(blocks);
#pragma omp parallel for schedule(dynamic,1) num_threads(workers) if(workers > 1)
            for (size_t b = 0; b < blocks; ++b) {
                auto& block = batch[b];
                try {
                    const size_t begin = b * records_per_block;
                    const size_t end = std::min(seqs.size(), begin + records_per_block);
                    for (size_t i = begin; i < end; ++i) {
                        block.total_nt += seqs[i].size();
                        scan(seqs[i], [&](uint64_t key, uint32_t backing) {
                            block.sampled.emplace_back(key, backing);
                        });
                    }
                } catch (...) {
                    block.error = std::current_exception();
                }
            }
            for (const auto& block : batch) {
                if (block.error) std::rethrow_exception(block.error);
                s.total_nt += block.total_nt;
                for (const auto& [key, backing] : block.sampled) add(key, backing);
            }
        });
    }

    size_t n_backings = KeepAll ? 0 : by_key.size();
    s.keys.reserve(by_key.size());
    for (const auto& [key, backing] : by_key) {
        s.keys.push_back(key);
        if constexpr (KeepAll) n_backings += backing.size();
    }
    if (n_backings > UINT32_MAX)
        throw std::runtime_error("too many backing variants for 32-bit offsets");
    std::sort(s.keys.begin(), s.keys.end());
    s.backings.reserve(n_backings);
    s.offsets.reserve(s.keys.size() + 1);
    s.offsets.push_back(0);
    for (uint64_t key : s.keys) {
        auto& backing = by_key.at(key);
        if constexpr (KeepAll) {
            std::sort(backing.begin(), backing.end());
            s.backings.insert(s.backings.end(), backing.begin(), backing.end());
        } else {
            s.backings.push_back(backing);
        }
        s.offsets.push_back(static_cast<uint32_t>(s.backings.size()));
    }
    return s;
}

}  // namespace detail

// Build a sketch from a FASTA of stranded CDS sequences.
inline Sketch sketch_cds(const std::string& fasta_path, int k, uint64_t scaled,
                         bool multi = false, int threads = 1) {
    return multi ? detail::sketch_cds_impl<true>(fasta_path, k, scaled, threads)
                 : detail::sketch_cds_impl<false>(fasta_path, k, scaled, threads);
}

struct CompareResult {
    size_t n1 = 0, n2 = 0, shared = 0;
    double containment = 0, mean_ham = 0, persite_div = 0;
    double pos_frac[3] = {0, 0, 0};
};

inline CompareResult compare(const Sketch& a, const Sketch& b, int threads = 1) {
    if (a.k != b.k) throw std::runtime_error("k mismatch");
    if (a.scaled != b.scaled)
        throw std::runtime_error("scaled mismatch: sketches sampled at "
                                 "different rates are not comparable");
    CompareResult r;
    r.n1 = a.keys.size();
    r.n2 = b.keys.size();
    size_t i = 0, j = 0;
    struct SharedKey { size_t ia, ib; int h; int pos[3]; };
    std::vector<SharedKey> shared;
    shared.reserve(std::min(a.keys.size(), b.keys.size()));
    while (i < a.keys.size() && j < b.keys.size()) {
        if (a.keys[i] < b.keys[j]) ++i;
        else if (a.keys[i] > b.keys[j]) ++j;
        else {
            shared.push_back({i, j, 0, {0, 0, 0}});
            ++i; ++j;
        }
    }
    r.shared = shared.size();
    const int T = std::max(1, threads);
#pragma omp parallel for schedule(static) num_threads(T) if(T > 1 && shared.size() >= 1024)
    for (long long m = 0; m < static_cast<long long>(shared.size()); ++m) {
        auto& row = shared[static_cast<size_t>(m)];
        const size_t ki = row.ia, kj = row.ib;
        int best_h = 1 << 30;
        size_t best_a = a.offsets[ki], best_b = b.offsets[kj];
        for (size_t ai = a.offsets[ki]; ai < a.offsets[ki + 1]; ++ai)
            for (size_t bi = b.offsets[kj]; bi < b.offsets[kj + 1]; ++bi) {
                const int h = backing_hamming(a.keys[ki], a.backings[ai], b.backings[bi], a.k);
                if (h < best_h) { best_h = h; best_a = ai; best_b = bi; }
            }
        row.h = best_h;
        for (int p = 0; p < 3; ++p)
            row.pos[p] = backing_hamming_pos(a.keys[ki], a.backings[best_a],
                                             b.backings[best_b], a.k, p);
    }
    long long ham_sum = 0, pos_sum[3] = {0, 0, 0};
    for (const auto& row : shared) {
        ham_sum += row.h;
        for (int p = 0; p < 3; ++p) pos_sum[p] += row.pos[p];
    }
    const size_t denom = std::min(r.n1, r.n2);
    r.containment = denom ? static_cast<double>(r.shared) / denom : 0.0;
    if (r.shared) {
        r.mean_ham = static_cast<double>(ham_sum) / r.shared;
        r.persite_div = static_cast<double>(ham_sum) / (r.shared * 3.0 * a.k);
        long long tot = ham_sum ? ham_sum : 1;
        for (int p = 0; p < 3; ++p)
            r.pos_frac[p] = static_cast<double>(pos_sum[p]) / tot;
    }
    return r;
}

}  // namespace msk
