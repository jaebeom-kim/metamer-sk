// FracMinHash sketch of metamers. The hash is computed on the AA key ONLY
// (co-sampling across diverged genomes; readme challenge 2); the codon
// backing is carried as payload. One canonical backing per key: the numeric
// (== lexicographic) minimum, matching the Python reference DB semantics.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include "extract.hpp"
#include "fasta.hpp"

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
    std::vector<uint32_t> backings;  // 27-bit payload, stored in 32 bits

    static constexpr uint64_t MAGIC = 0x4D534B3353ULL;  // "MSK3S"

    void save(const std::string& path) const {
        FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) throw std::runtime_error("cannot write " + path);
        uint64_t hdr[5] = {MAGIC, static_cast<uint64_t>(k), scaled,
                           total_nt, keys.size()};
        bool ok = std::fwrite(hdr, 8, 5, f) == 5
            && std::fwrite(keys.data(), 8, keys.size(), f) == keys.size()
            && std::fwrite(backings.data(), 4, backings.size(), f) == backings.size();
        ok = (std::fclose(f) == 0) && ok;
        if (!ok) throw std::runtime_error("short write to " + path);
    }

    static Sketch load(const std::string& path) {
        FILE* f = std::fopen(path.c_str(), "rb");
        if (!f) throw std::runtime_error("cannot read " + path);
        uint64_t hdr[5];
        if (std::fread(hdr, 8, 5, f) != 5 || hdr[0] != MAGIC)
            throw std::runtime_error("bad sketch file " + path);
        Sketch s;
        s.k = static_cast<int>(hdr[1]);
        s.scaled = hdr[2];
        s.total_nt = hdr[3];
        s.keys.resize(hdr[4]);
        s.backings.resize(hdr[4]);
        if (std::fread(s.keys.data(), 8, s.keys.size(), f) != s.keys.size() ||
            std::fread(s.backings.data(), 4, s.backings.size(), f) != s.backings.size())
            throw std::runtime_error("truncated sketch file " + path);
        std::fclose(f);
        return s;
    }
};

// Build a sketch from a (multi-)FASTA of stranded CDS sequences.
inline Sketch sketch_cds(const std::string& fasta_path, int k, uint64_t scaled) {
    const uint64_t thresh = (scaled <= 1) ? ~0ULL : ~0ULL / scaled;
    std::unordered_map<uint64_t, uint32_t> best;  // key -> min backing
    uint64_t total_nt = 0;
    read_fasta(fasta_path, [&](const std::string&, const std::string& seq) {
        total_nt += seq.size();
        scan_cds(seq, k, [&](uint64_t key, uint64_t back) {
            if (splitmix64(key) > thresh) return;
            auto it = best.find(key);
            if (it == best.end()) best.emplace(key, back);
            else if (backing_lex_less(key, static_cast<uint32_t>(back), it->second, k))
                it->second = static_cast<uint32_t>(back);
        });
    });
    Sketch s;
    s.k = k;
    s.scaled = scaled;
    s.total_nt = total_nt;
    s.keys.reserve(best.size());
    for (auto& kv : best) s.keys.push_back(kv.first);
    std::sort(s.keys.begin(), s.keys.end());
    s.backings.reserve(s.keys.size());
    for (uint64_t key : s.keys) s.backings.push_back(best[key]);
    return s;
}

struct CompareResult {
    size_t n1 = 0, n2 = 0, shared = 0;
    double containment = 0, mean_ham = 0, persite_div = 0;
    double pos_frac[3] = {0, 0, 0};
};

inline CompareResult compare(const Sketch& a, const Sketch& b) {
    if (a.k != b.k) throw std::runtime_error("k mismatch");
    if (a.scaled != b.scaled)
        throw std::runtime_error("scaled mismatch: sketches sampled at "
                                 "different rates are not comparable");
    CompareResult r;
    r.n1 = a.keys.size();
    r.n2 = b.keys.size();
    size_t i = 0, j = 0;
    long long ham_sum = 0, pos_sum[3] = {0, 0, 0};
    while (i < a.keys.size() && j < b.keys.size()) {
        if (a.keys[i] < b.keys[j]) ++i;
        else if (a.keys[i] > b.keys[j]) ++j;
        else {
            ++r.shared;
            ham_sum += backing_hamming(a.keys[i], a.backings[i], b.backings[j], a.k);
            for (int p = 0; p < 3; ++p)
                pos_sum[p] += backing_hamming_pos(a.keys[i], a.backings[i], b.backings[j], a.k, p);
            ++i; ++j;
        }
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
