// Reads-vs-DB metamer profiling: port of the validated Python prototype
// (../src/profile_metamers.py + grade_profiles.py v3 rules), with the
// conformal CI table from Push M baked in.
//
// Pipeline: load all genome sketches -> flat (key, genome, backing) index;
// stream six-frame read metamers, recording per matched key a count-weighted
// multiset of all distinct read backings; assign evidence to genomes by one
// of four modes (WTA = whole key to min-Hamming genome; EM = soft key
// responsibilities; BACKING = each DNA variant hard-routed to its best
// genome; BEM = EM at the backing level, recommended); per-genome soft
// stats -> lambda-hat (ratio of multiplicities, mean-multiplicity fallback
// at high coverage), read-error correction via multiplicity stratification,
// coverage-corrected containment, calibrated ANI (model B, M15-9),
// two-regime rule, detection rule (+ optional genus-level aggregation),
// conformal 90% CI.
#pragma once
#include <algorithm>
#include <cmath>
#include <array>
#include <cstdint>
#include <exception>
#include <fstream>
#include <string>
#include "openmp_compat.hpp"
#include <unordered_map>
#include <utility>
#include <vector>
#include "fasta.hpp"
#include "sketch.hpp"

namespace msk {

// Calibration (model B, M15-9) — coefficients fit in the parent repo on the
// 127 continuous-ANI GTDB pairs (src/profile_metamers.py fit_calibration):
// ANI = b0 + b1*naive + b2*div^2 + b3*log10(corr_cont)
constexpr double CAL_B0 = -51.0454;
constexpr double CAL_B1 = 1.51221;
constexpr double CAL_B2 = 321.638;
constexpr double CAL_B3 = 7.94274;

// Detection rule (pre-registered, REPORT.md Push F): assigned >= 50,
// assigned/matched >= 0.15, naive ANI >= 75.
constexpr int DET_MIN_ASSIGNED = 50;
constexpr double DET_MIN_AFRAC = 0.15;
constexpr double DET_MIN_NAIVE = 75.0;

// Read-side bias correction + conformal 90% CI (OVERNIGHT2 Phase 2;
// results/ci2_table.tsv, 22 communities, bem, 2026-12-31).
// est_corr = est - interp(est, BIAS_X, BIAS_Y); interval on est_corr.
constexpr double BIAS_X[6] = {80.7, 87.8, 92.4, 95.8, 97.0, 101.0};
constexpr double BIAS_Y[6] = {-1.18, -0.85, -0.69, 0.61, 0.0, 0.0};
inline double bias_correct(double est) {
    if (est <= BIAS_X[0]) return est - BIAS_Y[0];
    for (int i = 1; i < 6; ++i)
        if (est <= BIAS_X[i]) {
            double f = (est - BIAS_X[i - 1]) / (BIAS_X[i] - BIAS_X[i - 1]);
            return est - (BIAS_Y[i - 1] + f * (BIAS_Y[i] - BIAS_Y[i - 1]));
        }
    return est;
}
// Strata: evidence path {afrac, clearwins-only} x est band {>=95, 85-95, <85}
// x assigned band {>=600, 150-600, <150}. Interval = [e - q_hi, e - q_lo].
struct CiRow { double q_lo, q_hi; };
constexpr CiRow CI_TABLE[2][3][3] = {
    {  // afrac path
        {{-0.85, 1.27}, {-0.47, 2.62}, {-0.85, 1.83}},
        {{-1.60, 0.71}, {-2.75, 3.86}, {-3.29, 5.05}},
        {{-5.47, 2.81}, {-5.44, 2.85}, {-7.05, 2.49}},
    },
    {  // clearwins-only path
        {{-3.38, 0.07}, {-3.38, 0.07}, {-3.38, 0.07}},
        {{-3.40, 0.07}, {-3.42, 0.08}, {-3.40, 0.07}},
        {{-3.38, 0.07}, {-3.38, 0.07}, {-3.38, 0.07}},
    },
};
inline CiRow ci_lookup(double est_corr, int assigned, bool afrac_ok) {
    int ei = est_corr >= 95 ? 0 : (est_corr >= 85 ? 1 : 2);
    int ki = assigned >= 600 ? 0 : (assigned >= 150 ? 1 : 2);
    return CI_TABLE[afrac_ok ? 0 : 1][ei][ki];
}

struct GenomeResult {
    std::string name;
    std::string level = "genome";  // "genome" or "genus" (aggregated)
    size_t sketch = 0;
    int matched = 0, assigned = 0, clearwins = 0;
    double cont = 0, lambda = NAN, corr_cont = NAN;
    double div = NAN, div_raw = NAN, delta = 0, naive = NAN, cal = NAN, est = NAN;
    double est_corr = NAN;  // read-side bias-corrected estimate
    double ci_lo = NAN, ci_hi = NAN;
    double abundance = 0;  // sequence abundance (%), lambda * total_nt mass
    uint64_t total_nt = 0;
};

// Hidden-congener (variant) detection thresholds (OVERNIGHT2 Phase 3).
// Calibrated on controls: K-alone runs, 22 standard communities, 2%-error
// community must produce zero variant rows.
constexpr double VAR_HOST_MIN_EST = 96.0;   // host must be dominant
constexpr double VAR_HOST_MIN_CORRCONT = 0.8;
constexpr int VAR_MIN_DH = 2;               // error secondaries sit at dh=1
constexpr int VAR_MAX_DH = 13;              // beyond ~50% div = junk
constexpr double VAR_MIN_FRAC = 0.05;       // fraction of host keys w/ signal
constexpr int VAR_MIN_KEYS = 30;

class Profiler {
public:
    int k_ = 9;
    bool err_correct_ = true;
    // If >= 0: per-base substitution error rate from an external estimator
    // (e.g. skiver); delta is then eps * p_syn(0.271) instead of the internal
    // multiplicity stratification — which on real data with redundant
    // references absorbs strain-vs-reference divergence (Zymo: 23x inflation).
    double err_rate_ = -1.0;
    enum class Assign { WTA, EM, BACKING, BEM };
    Assign assign_ = Assign::WTA;
    int min_assigned_ = DET_MIN_ASSIGNED;
    double min_naive_ = DET_MIN_NAIVE;
    double min_afrac_ = DET_MIN_AFRAC;
    int min_clearwins_ = 50;  // OR-alternative to afrac (OVERNIGHT2 Phase 1)
    bool variants_ = true;    // hidden-congener detection (OVERNIGHT2 Phase 3)
    int threads_ = 1;         // read-scanning threads
    int frame_max_stops_ = -1;  // >=0: skip frames with more stops (Phase 5)
    mutable long frames_scanned_ = 0, frames_skipped_ = 0;
    mutable double delta_estimated_ = 0;
    std::vector<std::string> genus_;    // parallel to names_; "" = unknown
    std::vector<std::string> family_;   // parallel to names_; "" = unknown
    std::vector<std::string> species_;  // parallel to names_; "" = unknown

    // Load "genome<TAB>genus[<TAB>family[<TAB>species]]" map.
    void load_genus_map(const std::string& path) {
        struct Lin { std::string g, fa, sp; };
        std::unordered_map<std::string, Lin> m;
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot open " + path);
        std::string line;
        while (std::getline(in, line)) {
            std::vector<std::string> c;
            size_t p = 0;
            while (true) {
                auto q = line.find('\t', p);
                c.push_back(line.substr(p, q == std::string::npos
                                               ? std::string::npos : q - p));
                if (q == std::string::npos) break;
                p = q + 1;
            }
            if (c.size() < 2) continue;
            Lin l;
            l.g = c[1];
            if (c.size() > 2) l.fa = c[2];
            if (c.size() > 3) l.sp = c[3];
            m[c[0]] = l;
        }
        genus_.assign(names_.size(), "");
        family_.assign(names_.size(), "");
        species_.assign(names_.size(), "");
        for (size_t g = 0; g < names_.size(); ++g) {
            auto it = m.find(names_[g]);
            if (it != m.end()) {
                genus_[g] = it->second.g;
                family_[g] = it->second.fa;
                species_[g] = it->second.sp;
            }
        }
    }
    std::vector<std::string> names_;
    std::vector<uint64_t> gtotal_nt_;
    std::vector<size_t> gsketch_;
    // flat index sorted by key
    std::vector<uint64_t> ekey_;
    std::vector<uint32_t> eback_;
    std::vector<uint32_t> egid_;
    // unique keys + offsets
    std::vector<uint64_t> ukey_;
    std::vector<uint32_t> uoff_;

    uint64_t scaled_ = 0;

    // Single-file DB container: "MSKDB1", k, scaled, n_genomes, then per
    // genome {name_len, name, total_nt, n_keys, keys[], backings[]}.
    static constexpr uint64_t DB_MAGIC = 0x4D534B4442320000ULL;

    void save_db(const std::string& path) const {
        FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) throw std::runtime_error("cannot write " + path);
        uint64_t hdr[4] = {DB_MAGIC, static_cast<uint64_t>(k_), scaled_,
                           names_.size()};
        bool ok = std::fwrite(hdr, 8, 4, f) == 4;
        // entries are stored sorted globally; regroup per genome for writing
        std::vector<std::vector<std::pair<uint64_t, uint32_t>>> per(names_.size());
        for (size_t i = 0; i < ekey_.size(); ++i)
            per[egid_[i]].emplace_back(ekey_[i], eback_[i]);
        for (size_t g = 0; g < names_.size(); ++g) {
            uint64_t nl = names_[g].size(), nk = per[g].size();
            ok = ok && std::fwrite(&nl, 8, 1, f) == 1
                 && std::fwrite(names_[g].data(), 1, nl, f) == nl
                 && std::fwrite(&gtotal_nt_[g], 8, 1, f) == 1
                 && std::fwrite(&nk, 8, 1, f) == 1;
            for (const auto& kb : per[g]) {
                ok = ok && std::fwrite(&kb.first, 8, 1, f) == 1;
            }
            for (const auto& kb : per[g]) {
                ok = ok && std::fwrite(&kb.second, 4, 1, f) == 1;
            }
        }
        ok = (std::fclose(f) == 0) && ok;
        if (!ok) throw std::runtime_error("short write to " + path);
    }

    void load_db(const std::string& path) {
        FILE* f = std::fopen(path.c_str(), "rb");
        if (!f) throw std::runtime_error("cannot read " + path);
        uint64_t hdr[4];
        if (std::fread(hdr, 8, 4, f) != 4 || hdr[0] != DB_MAGIC)
            throw std::runtime_error("bad DB container " + path);
        size_t ngen = hdr[3];
        for (size_t g = 0; g < ngen; ++g) {
            uint64_t nl = 0, tnt = 0, nk = 0;
            if (std::fread(&nl, 8, 1, f) != 1) throw std::runtime_error("truncated DB");
            std::string name(nl, '\0');
            if (std::fread(&name[0], 1, nl, f) != nl
                || std::fread(&tnt, 8, 1, f) != 1
                || std::fread(&nk, 8, 1, f) != 1)
                throw std::runtime_error("truncated DB");
            Sketch s;
            s.k = static_cast<int>(hdr[1]);
            s.scaled = hdr[2];
            s.total_nt = tnt;
            s.keys.resize(nk);
            s.backings.resize(nk);
            s.offsets.resize(nk + 1);
            for (size_t i = 0; i <= nk; ++i) s.offsets[i] = static_cast<uint32_t>(i);
            if (std::fread(s.keys.data(), 8, nk, f) != nk
                || std::fread(s.backings.data(), 4, nk, f) != nk)
                throw std::runtime_error("truncated DB");
            add_genome(name, s);
        }
        std::fclose(f);
    }

    void add_genome(const std::string& name, const Sketch& s) {
        if (s.offsets.size() != s.keys.size() + 1)
            throw std::runtime_error("sketch has invalid backing offsets: " + name);
        for (size_t i = 0; i < s.keys.size(); ++i)
            if (s.offsets[i + 1] - s.offsets[i] != 1)
                throw std::runtime_error("multi-backing sketches are not supported by profile/index: " + name);
        if (names_.empty()) { k_ = s.k; scaled_ = s.scaled; }
        else if (s.k != k_) throw std::runtime_error("k mismatch in DB");
        else if (s.scaled != scaled_)
            throw std::runtime_error("scaled mismatch in DB: " + name);
        uint32_t gid = static_cast<uint32_t>(names_.size());
        names_.push_back(name);
        gtotal_nt_.push_back(s.total_nt);
        gsketch_.push_back(s.keys.size());
        for (size_t i = 0; i < s.keys.size(); ++i) {
            ekey_.push_back(s.keys[i]);
            eback_.push_back(s.backings[s.offsets[i]]);
            egid_.push_back(gid);
        }
    }

    void finalize() {
        std::vector<size_t> order(ekey_.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(),
                  [&](size_t a, size_t b) { return ekey_[a] < ekey_[b]; });
        std::vector<uint64_t> k2(ekey_.size());
        std::vector<uint32_t> b2(eback_.size());
        std::vector<uint32_t> g2(ekey_.size());
        for (size_t i = 0; i < order.size(); ++i) {
            k2[i] = ekey_[order[i]];
            b2[i] = eback_[order[i]];
            g2[i] = egid_[order[i]];
        }
        ekey_.swap(k2); eback_.swap(b2); egid_.swap(g2);
        for (size_t i = 0; i < ekey_.size(); ++i)
            if (i == 0 || ekey_[i] != ekey_[i - 1]) {
                ukey_.push_back(ekey_[i]);
                uoff_.push_back(static_cast<uint32_t>(i));
            }
        uoff_.push_back(static_cast<uint32_t>(ekey_.size()));
    }

    // index of unique key, or -1
    long ufind(uint64_t key) const {
        auto it = std::lower_bound(ukey_.begin(), ukey_.end(), key);
        if (it == ukey_.end() || *it != key) return -1;
        return it - ukey_.begin();
    }

    std::vector<GenomeResult> run(const std::string& reads_path) const {
        const size_t nu = ukey_.size();
        std::vector<uint32_t> mult(nu, 0);
        // Keep distinct backings in first-hit order across the logical shards.
        // BACKING uses that order to break ties in consensus counts.
        struct ReadBacking { uint32_t code, count, shard; };
        std::unordered_map<uint32_t, std::vector<ReadBacking>> backings;
        auto add_hit = [&](uint32_t u, uint32_t code, uint32_t shard) {
            ++mult[u];
            auto& variants = backings[u];
            auto found = std::find_if(variants.begin(), variants.end(),
                                      [code](const ReadBacking& b) { return b.code == code; });
            if (found != variants.end()) {
                ++found->count;
                if (found->shard <= shard) return;
                // A later batch's hit in an earlier shard comes first in
                // the original traversal. Move it after that shard's prior hits.
                found->shard = shard;
                auto pos = std::upper_bound(variants.begin(), found, shard,
                    [](uint32_t id, const ReadBacking& b) { return id < b.shard; });
                std::rotate(pos, found, found + 1);
            } else {
                auto pos = std::upper_bound(variants.begin(), variants.end(), shard,
                    [](uint32_t id, const ReadBacking& b) { return id < b.shard; });
                variants.insert(pos, {code, 1, shard});
            }
        };

        auto scan_read = [&](const std::string& seq, long& scanned, long& skipped, auto&& hit) {
            if (frame_max_stops_ >= 0)
                scan_sixframe_filtered(seq, k_, frame_max_stops_, scanned, skipped, hit);
            else
                scan_sixframe(seq, k_, hit);
        };
#ifdef _OPENMP
        const size_t shards = static_cast<size_t>(std::max(1, threads_));
#else
        const size_t shards = 1;
#endif
        if (shards == 1) {
            read_fasta(reads_path, [&](const std::string&, const std::string& seq) {
                scan_read(seq, frames_scanned_, frames_skipped_, [&](uint64_t key, uint64_t back) {
                    const long u = ufind(key);
                    if (u >= 0) add_hit(static_cast<uint32_t>(u), static_cast<uint32_t>(back), 0);
                });
            });
        } else {
            // Recreate the old round-robin shards even if OpenMP uses fewer
            // workers. Each batch only buffers hits for its own reads.
            size_t first_shard = 0;
            read_fasta_batches(reads_path, [&](const std::vector<std::string>& reads) {
                struct ShardHits {
                    std::vector<std::pair<uint32_t, uint32_t>> hits;
                    long scanned = 0, skipped = 0;
                    std::exception_ptr error;
                };
                const size_t active = std::min(shards, reads.size());
                std::vector<ShardHits> batch(active);
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(active)) if(active > 1)
                for (size_t slot = 0; slot < active; ++slot) {
                    auto& result = batch[slot];
                    try {
                        auto hit = [&](uint64_t key, uint64_t back) {
                            const long u = ufind(key);
                            if (u >= 0)
                                result.hits.emplace_back(static_cast<uint32_t>(u),
                                                         static_cast<uint32_t>(back));
                        };
                        for (size_t i = slot; i < reads.size(); i += shards)
                            scan_read(reads[i], result.scanned, result.skipped, hit);
                    } catch (...) {
                        result.error = std::current_exception();
                    }
                }
                for (size_t slot = 0; slot < active; ++slot) {
                    const auto& result = batch[slot];
                    if (result.error) std::rethrow_exception(result.error);
                    frames_scanned_ += result.scanned;
                    frames_skipped_ += result.skipped;
                    const auto shard = static_cast<uint32_t>((first_shard + slot) % shards);
                    for (const auto& [u, back] : result.hits)
                        add_hit(u, back, shard);
                }
                first_shard = (first_shard + reads.size()) % shards;
            });
        }

        const size_t ng = names_.size();
        // pass 1: matched counts + per-(entry) min-ham cached via recompute later
        std::vector<int> matched(ng, 0);
        for (size_t u = 0; u < nu; ++u) {
            if (!mult[u]) continue;
            for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                ++matched[egid_[e]];
        }
        // pass 2: per-(matched key, entry) min Hamming against read backings;
        // compact lists of matched entries. Also count per-genome CLEAR WINS:
        // keys where the genome beats every competitor strictly at h <= 1 (or
        // is the key's only holder, same h bar). A genuinely present genome's
        // own reads hit its sketch at h=0; shadows tie or lose; deep-homology
        // FPs win only at large h — so clear wins separate rare true members
        // from both (OVERNIGHT2 Phase 1).
        std::vector<size_t> mu;              // matched unique-key indices
        std::vector<int> eham(ekey_.size(), -1);
        std::vector<int> clearwins(names_.size(), 0);
        for (size_t u = 0; u < nu; ++u) {
            if (!mult[u]) continue;
            mu.push_back(u);
        }
        struct ClearWin { uint32_t genome = 0; bool won = false; };
        std::vector<ClearWin> key_clearwin(mu.size());
#pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && mu.size() >= 512)
        for (long long mi = 0; mi < static_cast<long long>(mu.size()); ++mi) {
            const size_t u = mu[static_cast<size_t>(mi)];
            const auto& v = backings.at(static_cast<uint32_t>(u));
            int best_h = 1 << 30, second_h = 1 << 30;
            uint32_t best_e = uoff_[u];
            for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                int h = 1 << 30;
                for (const auto& p : v)
                    h = std::min(h, backing_hamming(ukey_[u], p.code, eback_[e], k_));
                eham[e] = h;
                if (h < best_h) { second_h = best_h; best_h = h; best_e = e; }
                else if (h < second_h) second_h = h;
            }
            if (best_h <= 1 && best_h < second_h)
                key_clearwin[static_cast<size_t>(mi)] = {egid_[best_e], true};
        }
        // Integer reduction in the original key order preserves exact output.
        for (const auto& w : key_clearwin)
            if (w.won) ++clearwins[w.genome];

        // assignment stage -> soft per-genome stats (WTA produces 0/1 weights)
        // strata: multiplicity-1 vs >=2 (error correction), counts for lambda
        std::vector<double> assigned(ng, 0), n1(ng, 0), n2(ng, 0);
        std::vector<double> nm1(ng, 0), nm2p(ng, 0), multsum(ng, 0);
        std::vector<double> hamsum_m1(ng, 0), hamsum_m2p(ng, 0);

        // w = assigned-key weight; h = Hamming; m = multiplicity backing the
        // (key, genome) contribution — key-level for WTA/EM, per-genome routed
        // counts for BACKING mode.
        auto accumulate_m = [&](uint32_t g, double w, double h, double m) {
            assigned[g] += w;
            multsum[g] += w * m;
            if (m < 1.5) {
                nm1[g] += w;
                hamsum_m1[g] += w * h;
                n1[g] += w;
            } else {
                nm2p[g] += w;
                hamsum_m2p[g] += w * h;
                if (m < 2.5) n2[g] += w;
            }
        };
        auto accumulate = [&](size_t u, uint32_t g, double w, double h) {
            accumulate_m(g, w, h, mult[u]);
        };

        if (assign_ == Assign::WTA) {
            // winner-take-all: min ham; tie -> larger matched count
            struct Winner { int32_t genome = -1; int h = 1 << 30; };
            std::vector<Winner> winners(mu.size());
#pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && mu.size() >= 512)
            for (long long mi = 0; mi < static_cast<long long>(mu.size()); ++mi) {
                const size_t u = mu[static_cast<size_t>(mi)];
                int best_h = 1 << 30;
                int32_t best_g = -1;
                for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                    int h = eham[e];
                    uint32_t g = egid_[e];
                    if (h < best_h || (h == best_h && best_g >= 0 &&
                                       matched[g] > matched[best_g])) {
                        best_h = h;
                        best_g = static_cast<int32_t>(g);
                    }
                }
                winners[static_cast<size_t>(mi)] = {best_g, best_h};
            }
            for (size_t mi = 0; mi < mu.size(); ++mi)
                if (winners[mi].genome >= 0)
                    accumulate(mu[mi], winners[mi].genome, 1.0, winners[mi].h);
        } else if (assign_ == Assign::BACKING) {
            // Each distinct (backing, count) routes independently to the genome
            // whose reference backing it matches best. Error guard: count-1
            // backings within Hamming 2 of the key's count-majority (consensus)
            // backing are folded into the consensus instead of routing alone.
            struct Routed { uint32_t genome; double count; int h; };
            std::vector<std::vector<Routed>> routes(mu.size());
#pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && mu.size() >= 256)
            for (long long mi = 0; mi < static_cast<long long>(mu.size()); ++mi) {
                const size_t u = mu[static_cast<size_t>(mi)];
                auto& output = routes[static_cast<size_t>(mi)];
                auto v = backings.at(static_cast<uint32_t>(u));  // copy (we fold)
                // consensus = max-count backing
                size_t ci = 0;
                for (size_t i = 1; i < v.size(); ++i)
                    if (v[i].count > v[ci].count) ci = i;
                if (v.size() > 1) {
                    for (size_t i = 0; i < v.size(); ++i) {
                        if (i == ci || v[i].count != 1) continue;
                        if (backing_hamming(ukey_[u], v[i].code, v[ci].code, k_) <= 2) {
                            v[ci].count += v[i].count;
                            v[i].count = 0;  // folded
                        }
                    }
                }
                // route each surviving backing; collect per-genome (count, min h)
                std::unordered_map<uint32_t, std::pair<double, int>> got;
                for (const auto& p : v) {
                    if (p.count == 0) continue;
                    int best_h = 1 << 30;
                    int32_t best_g = -1;
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        int h = backing_hamming(ukey_[u], p.code, eback_[e], k_);
                        uint32_t g = egid_[e];
                        if (h < best_h || (h == best_h && best_g >= 0 &&
                                           matched[g] > matched[best_g])) {
                            best_h = h;
                            best_g = static_cast<int32_t>(g);
                        }
                    }
                    if (best_g < 0) continue;
                    auto& slot = got[best_g];
                    bool first_insert = (slot.first == 0);
                    slot.first += p.count;
                    slot.second = first_insert ? best_h
                                               : std::min(slot.second, best_h);
                }
                for (const auto& kv : got)
                    output.push_back({kv.first, kv.second.first, kv.second.second});
            }
            for (const auto& per_key : routes)
                for (const auto& item : per_key)
                    accumulate_m(item.genome, 1.0, item.h, item.count);
        } else if (assign_ == Assign::BEM) {
            // Backing-level EM: observation unit = one distinct read backing
            // (with its copy count) of one key. Soft responsibilities
            // r ∝ pi_g * Binom(h(backing, ref_g) | 3k, d_g), so different DNA
            // versions of the same key can flow to different genomes. No
            // error-fold guard: an error backing is pulled to its true source
            // by the likelihood itself.
            const double SITES = 3.0 * k_;
            // flatten observations: for each (key, backing) x entry, cache h
            struct Obs { uint32_t u, count; uint32_t e_begin, e_end; };
            std::vector<Obs> obs;
            std::vector<int> oham;        // h per (obs, entry), flattened
            std::vector<uint32_t> oent;   // entry index per (obs, entry)
            for (size_t u : mu) {
                const auto& v = backings.at(static_cast<uint32_t>(u));
                for (const auto& p : v) {
                    Obs o;
                    o.u = static_cast<uint32_t>(u);
                    o.count = p.count;
                    o.e_begin = static_cast<uint32_t>(oent.size());
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        oent.push_back(e);
                        oham.push_back(backing_hamming(ukey_[u], p.code, eback_[e], k_));
                    }
                    o.e_end = static_cast<uint32_t>(oent.size());
                    obs.push_back(o);
                }
            }
            // init pi from matched key counts, d from per-genome mean min-ham
            std::vector<double> pi(ng, 0), dvg(ng, 0.02), hsum(ng, 0), hcnt(ng, 0);
            for (size_t u : mu)
                for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                    pi[egid_[e]] += 1;
                    hsum[egid_[e]] += eham[e];
                    hcnt[egid_[e]] += 1;
                }
            double tot = 0;
            for (size_t g = 0; g < ng; ++g) tot += pi[g];
            for (size_t g = 0; g < ng; ++g) {
                pi[g] = std::max(pi[g] / tot, 1e-12);
                if (hcnt[g] > 0)
                    dvg[g] = std::min(std::max(hsum[g] / (hcnt[g] * SITES), 1e-4), 0.4);
            }
            std::vector<double> resp(oent.size(), 0.0);
            auto e_step = [&]() {
                // Each observation owns a disjoint responsibility range.
#pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && obs.size() >= 512)
                for (long long oi = 0; oi < static_cast<long long>(obs.size()); ++oi) {
                    const Obs& o = obs[static_cast<size_t>(oi)];
                    double zmax = -1e300;
                    for (uint32_t i = o.e_begin; i < o.e_end; ++i) {
                        uint32_t g = egid_[oent[i]];
                        double h = oham[i];
                        double z = std::log(pi[g]) + h * std::log(dvg[g])
                                   + (SITES - h) * std::log1p(-dvg[g]);
                        resp[i] = z;
                        zmax = std::max(zmax, z);
                    }
                    double zsum = 0;
                    for (uint32_t i = o.e_begin; i < o.e_end; ++i) {
                        resp[i] = std::exp(resp[i] - zmax);
                        zsum += resp[i];
                    }
                    for (uint32_t i = o.e_begin; i < o.e_end; ++i)
                        resp[i] /= zsum;
                }
            };
            for (int iter = 0; iter < 30; ++iter) {
                e_step();
                std::vector<double> npi(ng, 0), nh(ng, 0), nw(ng, 0);
                for (const Obs& o : obs)
                    for (uint32_t i = o.e_begin; i < o.e_end; ++i) {
                        uint32_t g = egid_[oent[i]];
                        double w = o.count * resp[i];
                        npi[g] += w;
                        nh[g] += w * oham[i];
                        nw[g] += w;
                    }
                double dmax = 0, ntot = 0;
                for (size_t g = 0; g < ng; ++g) ntot += npi[g];
                for (size_t g = 0; g < ng; ++g) {
                    double p = std::max(npi[g] / std::max(ntot, 1e-12), 1e-12);
                    dmax = std::max(dmax, std::fabs(p - pi[g]));
                    pi[g] = p;
                    if (nw[g] > 1e-9)
                        dvg[g] = std::min(std::max(nh[g] / (nw[g] * SITES), 1e-4), 0.4);
                }
                if (dmax < 1e-7) break;
            }
            e_step();  // final responsibilities under converged parameters
            // per (key, genome): soft assigned weight = fraction of the key's
            // read copies won; multiplicity = copies won; hamming = resp-
            // weighted mean h of the copies won.
            std::unordered_map<uint32_t, std::array<double, 3>> acc;  // g -> {copies, cw_h, keycopies implicit}
            size_t oi = 0;
            for (size_t ui = 0; ui < mu.size(); ) {
                size_t u = mu[ui];
                acc.clear();
                double key_copies = 0;
                // all obs of this key are contiguous in `obs`
                while (oi < obs.size() && obs[oi].u == u) {
                    const Obs& o = obs[oi];
                    key_copies += o.count;
                    for (uint32_t i = o.e_begin; i < o.e_end; ++i) {
                        double w = o.count * resp[i];
                        if (w < 1e-9) continue;
                        auto& a = acc[egid_[oent[i]]];
                        a[0] += w;             // copies won
                        a[1] += w * oham[i];   // copy-weighted hamming
                    }
                    ++oi;
                }
                for (const auto& kv : acc) {
                    double copies = kv.second[0];
                    if (copies < 1e-6 || key_copies <= 0) continue;
                    double wkey = copies / key_copies;      // soft assigned key
                    double hmean = kv.second[1] / copies;
                    accumulate_m(kv.first, wkey, hmean, copies);
                }
                ++ui;
            }
        } else {
            // EM soft assignment: r_ug ∝ pi_g * Binom(h_ug | 3k, d_g).
            // pi = genome key-mass share; d = per-site divergence.
            const double SITES = 3.0 * k_;
            std::vector<double> pi(ng, 0), dvg(ng, 0.02), hsum(ng, 0), cnt(ng, 0);
            for (size_t u : mu)
                for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                    pi[egid_[e]] += 1;
                    hsum[egid_[e]] += eham[e];
                    cnt[egid_[e]] += 1;
                }
            double tot = 0;
            for (size_t g = 0; g < ng; ++g) tot += pi[g];
            for (size_t g = 0; g < ng; ++g) {
                pi[g] = std::max(pi[g] / tot, 1e-12);
                if (cnt[g] > 0)
                    dvg[g] = std::min(std::max(hsum[g] / (cnt[g] * SITES), 1e-4), 0.4);
            }
            std::vector<double> resp(ekey_.size(), 0.0);
            auto e_step = [&]() {
                // Each unique key owns a disjoint entry range in resp.
#pragma omp parallel for schedule(static) num_threads(threads_) if(threads_ > 1 && mu.size() >= 512)
                for (long long mi = 0; mi < static_cast<long long>(mu.size()); ++mi) {
                    const size_t u = mu[static_cast<size_t>(mi)];
                    double zmax = -1e300;
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        uint32_t g = egid_[e];
                        double h = eham[e];
                        double z = std::log(pi[g]) + h * std::log(dvg[g])
                                   + (SITES - h) * std::log1p(-dvg[g]);
                        resp[e] = z;
                        zmax = std::max(zmax, z);
                    }
                    double zsum = 0;
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        resp[e] = std::exp(resp[e] - zmax);
                        zsum += resp[e];
                    }
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                        resp[e] /= zsum;
                }
            };
            for (int iter = 0; iter < 30; ++iter) {
                e_step();
                std::vector<double> npi(ng, 0), nh(ng, 0), nw(ng, 0);
                for (size_t u : mu)
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        uint32_t g = egid_[e];
                        npi[g] += resp[e];
                        nh[g] += resp[e] * eham[e];
                        nw[g] += resp[e];
                    }
                // M-step
                double dmax = 0, ntot = 0;
                for (size_t g = 0; g < ng; ++g) ntot += npi[g];
                for (size_t g = 0; g < ng; ++g) {
                    double p = std::max(npi[g] / std::max(ntot, 1e-12), 1e-12);
                    dmax = std::max(dmax, std::fabs(p - pi[g]));
                    pi[g] = p;
                    if (nw[g] > 1e-9)
                        dvg[g] = std::min(std::max(nh[g] / (nw[g] * SITES), 1e-4), 0.4);
                }
                if (dmax < 1e-7) break;
            }
            e_step();  // final responsibilities under converged parameters
            for (size_t u : mu)
                for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                    if (resp[e] > 1e-6)
                        accumulate(u, egid_[e], resp[e], eham[e]);
        }
        // sample-level contamination delta: pooled per-site divergence gap
        // between the strata on genomes well-covered in both
        double dnum = 0, dden = 0;
        for (size_t g = 0; g < ng; ++g) {
            if (nm1[g] >= 100 && nm2p[g] >= 100) {
                double d1 = hamsum_m1[g] / (nm1[g] * 3.0 * k_);
                double d2 = hamsum_m2p[g] / (nm2p[g] * 3.0 * k_);
                double w = std::min(nm1[g], nm2p[g]);
                dnum += w * (d1 - d2);
                dden += w;
            }
        }
        double delta = (dden > 0 && err_correct_) ? std::max(dnum / dden, 0.0) : 0.0;
        if (err_rate_ >= 0.0 && err_correct_)
            delta = err_rate_ * 0.271;  // p_syn: group-preserving fraction
        delta_estimated_ = delta;

        // shared result math over pooled raw statistics
        struct Pool {
            double assigned = 0, nm1 = 0, nm2p = 0, hm1 = 0, hm2p = 0,
                   n1 = 0, n2 = 0, msum = 0;
            int matched = 0;
            size_t sketch = 0;
            uint64_t total_nt = 0;
        };
        auto make_result = [&](const Pool& p, const std::string& name,
                               const std::string& level,
                               bool enforce_est_floor) -> GenomeResult {
            GenomeResult r;  // r.cal NaN marks rejection
            r.name = name;
            r.level = level;
            r.sketch = p.sketch;
            r.matched = p.matched;
            r.assigned = static_cast<int>(p.assigned + 0.5);
            r.total_nt = p.total_nt;
            r.cont = static_cast<double>(p.matched) / p.sketch;
            const double sites = p.assigned * 3.0 * k_;
            r.div_raw = (p.hm1 + p.hm2p) / sites;
            double ham_corr = p.hm2p
                + std::max(p.hm1 - delta * p.nm1 * 3.0 * k_, 0.0);
            r.div = ham_corr / sites;
            r.delta = delta;
            r.naive = 100.0 * (1.0 - r.div);
            if (r.naive < min_naive_) return r;
            if (p.n1 >= 5 && p.n2 >= 3)
                r.lambda = 2.0 * p.n2 / p.n1;
            else if (p.assigned > 0 && p.msum / p.assigned >= 3.0)
                // high coverage: multiplicity-1/2 keys vanish and the ratio
                // estimator is undefined; mean multiplicity ≈ lambda there
                // (E[mult | mult>=1] = lambda/(1-e^-lambda) -> lambda).
                r.lambda = p.msum / p.assigned;
            double acont = p.assigned / p.sketch;
            if (!std::isnan(r.lambda) && r.lambda > 0)
                r.corr_cont = std::min(acont / (1.0 - std::exp(-r.lambda)), 1.0);
            if (!std::isnan(r.corr_cont) && r.corr_cont > 0)
                r.cal = CAL_B0 + CAL_B1 * r.naive + CAL_B2 * r.div * r.div
                        + CAL_B3 * std::log10(r.corr_cont);
            if (std::isnan(r.cal)) return r;
            r.est = (!std::isnan(r.corr_cont) && r.corr_cont >= 0.8) ? r.naive : r.cal;
            r.est_corr = bias_correct(r.est);
            // scope bar (notes/limitations.md): calibrated detections require
            // the CORRECTED estimate >= the ANI floor too; the naive-only
            // floor admitted deep-homology/family-echo rows whose own
            // calibration says <75 (the entire measured purity cost).
            if (enforce_est_floor && r.est_corr < min_naive_) {
                r.cal = NAN;  // rejection marker
                return r;
            }
            bool afrac_ok = static_cast<double>(p.assigned)
                                / std::max(p.matched, 1) >= DET_MIN_AFRAC;
            CiRow ci = ci_lookup(r.est_corr, r.assigned, afrac_ok);
            r.ci_lo = r.est_corr - ci.q_hi;
            r.ci_hi = r.est_corr - ci.q_lo;
            // fallback lambda from ASSIGNED containment, not matched: matched
            // is inflated by other organisms' reads on shared keys, which
            // would give a rare genome phantom abundance.
            double lam = std::isnan(r.lambda)
                             ? -std::log(std::max(1.0 - acont, 1e-6))
                             : r.lambda;
            r.abundance = lam * static_cast<double>(r.total_nt);
            return r;
        };
        auto pool_of = [&](size_t g) {
            Pool p;
            p.assigned = assigned[g]; p.nm1 = nm1[g]; p.nm2p = nm2p[g];
            p.hm1 = hamsum_m1[g]; p.hm2p = hamsum_m2p[g];
            p.n1 = n1[g]; p.n2 = n2[g]; p.msum = multsum[g];
            p.matched = matched[g]; p.sketch = gsketch_[g];
            p.total_nt = gtotal_nt_[g];
            return p;
        };

        std::vector<GenomeResult> out;
        double mass_total = 0;
        std::vector<bool> detected(ng, false);
        for (size_t g = 0; g < ng; ++g) {
            if (assigned[g] < min_assigned_) continue;
            // evidence gate: shadow-ratio test OR clear-wins test
            bool afrac_ok =
                assigned[g] / std::max(matched[g], 1) >= min_afrac_;
            bool clearwin_ok = clearwins[g] >= min_clearwins_;
            if (!afrac_ok && !clearwin_ok) continue;
            GenomeResult r = make_result(pool_of(g), names_[g], "genome", true);
            if (std::isnan(r.cal)) continue;
            r.clearwins = clearwins[g];
            detected[g] = true;
            mass_total += r.abundance;
            out.push_back(std::move(r));
        }

        // species-level aggregation (real-data finding, Zymo E. coli): when a
        // species has MANY reference assemblies, bem splits a present
        // organism's evidence across them and no single genome passes the
        // gates. Pool sub-threshold candidates per species (no afrac
        // requirement — splitting is exactly what destroys afrac) and emit a
        // species row via the best representative. Pool semantics: assigned/
        // cw/hamming sums are per-organism evidence (responsibilities sum,
        // no double count); sketch/matched taken from the representative.
        if (!species_.empty()) {
            // suppress at GENUS level: a detected congener explains sibling-
            // species echoes (Listeria _B detected -> no _D species row); a
            // split species with NO congener detected (Zymo E. coli) rescues.
            std::unordered_map<std::string, bool> sgenus_detected;
            for (size_t g = 0; g < ng; ++g)
                if (detected[g] && !genus_[g].empty())
                    sgenus_detected[genus_[g]] = true;
            std::unordered_map<std::string, std::vector<size_t>> scand;
            for (size_t g = 0; g < ng; ++g) {
                if (detected[g] || species_[g].empty()) continue;
                if (sgenus_detected.count(genus_[g])) continue;
                if (matched[g] < 20 || assigned[g] < 1) continue;
                double ham_c = hamsum_m2p[g]
                    + std::max(hamsum_m1[g] - delta * nm1[g] * 3.0 * k_, 0.0);
                double div_g = ham_c / std::max(assigned[g] * 3.0 * k_, 1e-9);
                if (100.0 * (1.0 - div_g) < min_naive_) continue;
                scand[species_[g]].push_back(g);
            }
            for (auto& kv : scand) {
                if (kv.second.size() < 2) continue;  // pooling needs splitting
                Pool p;
                size_t best = kv.second.front();
                int cwsum = 0;
                for (size_t g : kv.second) {
                    p.assigned += assigned[g]; p.nm1 += nm1[g]; p.nm2p += nm2p[g];
                    p.hm1 += hamsum_m1[g]; p.hm2p += hamsum_m2p[g];
                    p.n1 += n1[g]; p.n2 += n2[g]; p.msum += multsum[g];
                    cwsum += clearwins[g];
                    if (assigned[g] > assigned[best]) best = g;
                }
                p.matched = matched[best];
                p.sketch = gsketch_[best];
                p.total_nt = gtotal_nt_[best];
                if (p.assigned < min_assigned_) continue;
                GenomeResult r = make_result(
                    p, "species:" + kv.first + "|" + names_[best], "species",
                    true);
                if (std::isnan(r.cal)) continue;
                r.clearwins = cwsum;
                // same quality gate family as genus rescue
                if (r.naive < 80.0 || r.clearwins < 5) continue;
                // abundance: splitting wrecks per-genome multiplicities, but
                // the organism's coverage is (total copies won by the species)
                // over its distinct keys (representative's matched count).
                double lam_sp = p.msum / std::max(p.matched, 1);
                r.lambda = lam_sp;
                r.abundance = lam_sp * static_cast<double>(r.total_nt);
                detected[best] = true;  // suppresses genus rescue for this genus
                mass_total += r.abundance;
                out.push_back(std::move(r));
            }
        }

        // genus-level aggregation (Push I semantics): sub-threshold candidates
        // in genera with no detected genome; genus sum must reach the same
        // assigned-key threshold.
        if (!genus_.empty()) {
            std::unordered_map<std::string, bool> genus_detected;
            std::unordered_map<std::string, bool> family_detected;
            for (size_t g = 0; g < ng; ++g)
                if (detected[g]) {
                    if (!genus_[g].empty()) genus_detected[genus_[g]] = true;
                    if (!family_[g].empty()) family_detected[family_[g]] = true;
                }
            std::unordered_map<std::string, std::vector<size_t>> cands;
            for (size_t g = 0; g < ng; ++g) {
                if (detected[g] || genus_[g].empty()) continue;
                if (genus_detected.count(genus_[g])) continue;
                // family-echo suppression: if a genome of the same FAMILY is
                // already detected, this genus's sub-threshold signal is
                // explained by that relative — do not rescue (the s11-class
                // true rescue has no detected family relative).
                if (!family_[g].empty() && family_detected.count(family_[g]))
                    continue;
                if (matched[g] < 20 || assigned[g] < 1) continue;
                if (assigned[g] / std::max(matched[g], 1) < min_afrac_) continue;
                // same error-corrected divergence as the genome-level path
                double ham_c = hamsum_m2p[g]
                    + std::max(hamsum_m1[g] - delta * nm1[g] * 3.0 * k_, 0.0);
                double div_g = ham_c / std::max(assigned[g] * 3.0 * k_, 1e-9);
                if (100.0 * (1.0 - div_g) < min_naive_) continue;
                cands[genus_[g]].push_back(g);
            }
            for (auto& kv : cands) {
                Pool p;
                size_t best = kv.second.front();
                for (size_t g : kv.second) {
                    p.assigned += assigned[g]; p.nm1 += nm1[g]; p.nm2p += nm2p[g];
                    p.hm1 += hamsum_m1[g]; p.hm2p += hamsum_m2p[g];
                    p.n1 += n1[g]; p.n2 += n2[g]; p.msum += multsum[g];
                    p.matched += matched[g];
                    p.sketch += gsketch_[g];
                    if (assigned[g] > assigned[best]) best = g;
                }
                p.total_nt = gtotal_nt_[best];
                if (p.assigned < min_assigned_) continue;
                GenomeResult r = make_result(
                    p, "genus:" + kv.first + "|" + names_[best], "genus", false);
                if (std::isnan(r.cal)) continue;
                for (size_t g : kv.second) r.clearwins += clearwins[g];
                // genus-rescue quality gate: deep-homology background pools
                // at naive ~75-77 with ~0 clear wins; the validated true
                // rescue (s11 Mycoplasmopsis) sits at naive 85.5 / cw 13.
                if (r.naive < 80.0 || r.clearwins < 5) continue;
                mass_total += r.abundance;
                out.push_back(std::move(r));
            }
        }
        // hidden-congener (variant) detection: secondary backings that no DB
        // genome explains, recurring under a dominant host (OVERNIGHT2 Phase 3)
        if (variants_) {
            std::vector<char> dominant(ng, 0);
            for (const auto& r : out)
                if (r.level == "genome" && r.est_corr >= VAR_HOST_MIN_EST
                    && !std::isnan(r.corr_cont)
                    && r.corr_cont >= VAR_HOST_MIN_CORRCONT) {
                    for (size_t g = 0; g < ng; ++g)
                        if (names_[g] == r.name) { dominant[g] = 1; break; }
                }
            struct VStat {
                int elig = 0, sig = 0;
                long long dhsum = 0;
                double copies = 0;
            };
            std::unordered_map<uint32_t, VStat> vs;
            for (size_t u : mu) {
                const auto& v = backings.at(static_cast<uint32_t>(u));
                // eligibility: host present at this key (its own entry at dh<=1)
                for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                    if (dominant[egid_[e]] && eham[e] <= 1)
                        ++vs[egid_[e]].elig;
                // unexplained secondary backings
                int best_host_dh = 1 << 30;
                int32_t best_host = -1;
                double cnt = 0;
                for (const auto& p : v) {
                    int gmin = 1 << 30;
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                        gmin = std::min(gmin,
                                        backing_hamming(ukey_[u], p.code, eback_[e], k_));
                    if (gmin < VAR_MIN_DH || gmin > VAR_MAX_DH)
                        continue;  // explained by some genome, or junk
                    // attribute to the closest dominant host at this key
                    for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                        if (!dominant[egid_[e]] || eham[e] > 1) continue;
                        int dh = backing_hamming(ukey_[u], p.code, eback_[e], k_);
                        if (dh < best_host_dh) {
                            best_host_dh = dh;
                            best_host = static_cast<int32_t>(egid_[e]);
                        }
                    }
                    cnt += p.count;
                }
                if (best_host >= 0 && best_host_dh <= VAR_MAX_DH) {
                    auto& s = vs[best_host];
                    ++s.sig;
                    s.dhsum += best_host_dh;
                    s.copies += cnt;
                }
            }
            for (const auto& kv : vs) {
                const VStat& s = kv.second;
                if (s.sig < VAR_MIN_KEYS || s.elig < 1) continue;
                if (static_cast<double>(s.sig) / s.elig < VAR_MIN_FRAC) continue;
                double mean_dh = static_cast<double>(s.dhsum) / s.sig;
                // invert truncated-binomial mean E[dh | dh>=2, Binom(3k, d)]
                double d_hat = mean_dh / (3.0 * k_);
                for (int it = 0; it < 40; ++it) {
                    double n = 3.0 * k_, q = 1.0 - d_hat;
                    double p0 = std::pow(q, n);
                    double p1 = n * d_hat * std::pow(q, n - 1);
                    double trunc = 1.0 - p0 - p1;
                    if (trunc < 1e-9) break;
                    double mean_full = n * d_hat;
                    double mean_trunc = (mean_full - p1) / trunc;  // E[dh|>=2]
                    d_hat *= mean_dh / std::max(mean_trunc, 1e-9);
                    d_hat = std::min(std::max(d_hat, 1e-4), 0.5);
                }
                GenomeResult r;
                r.level = "variant";
                r.name = "variant-under:" + names_[kv.first];
                r.sketch = gsketch_[kv.first];
                r.matched = s.elig;
                r.assigned = s.sig;
                r.div = d_hat;
                r.naive = 100.0 * (1.0 - d_hat);
                r.est = r.naive;
                r.est_corr = bias_correct(r.est);
                // variant ANI runs ~+3-4 high vs truth (selection toward
                // host-explained backings); no calibrated CI yet — report NaN
                // rather than a false interval. Treat est as an upper bound.
                r.ci_lo = NAN;
                r.ci_hi = NAN;
                r.lambda = s.copies / std::max(s.elig, 1);
                r.total_nt = gtotal_nt_[kv.first];
                r.abundance = r.lambda * static_cast<double>(r.total_nt);
                mass_total += r.abundance;
                out.push_back(std::move(r));
            }
        }

        // NOTE: empirical-Bayes abundance shrinkage toward the community mean
        // was implemented and REVERTED (OVERNIGHT2 Phase 4.6): on log-spread
        // communities it biases genuine low-abundance members upward
        // (member L1 1.04 -> 1.28 on s7). Uncertainty is communicated via
        // CIs instead.
        for (auto& r : out)
            r.abundance = 100.0 * r.abundance / std::max(mass_total, 1e-12);
        std::sort(out.begin(), out.end(),
                  [](const GenomeResult& a, const GenomeResult& b) {
                      return a.abundance > b.abundance;
                  });
        return out;
    }
};

}  // namespace msk
