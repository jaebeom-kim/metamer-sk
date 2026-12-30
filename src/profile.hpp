// Reads-vs-DB metamer profiling: port of the validated Python prototype
// (../src/profile_metamers.py + grade_profiles.py v3 rules), with the
// conformal CI table from Push M baked in.
//
// Pipeline: load all genome sketches -> flat (key, genome, backing) index;
// stream six-frame read metamers, count multiplicities + up to 3 distinct
// backings for keys present in the DB; per genome: matched keys, min-Hamming;
// winner-take-all key reassignment (min Hamming, tie -> genome with more
// matched keys); assigned-key stats -> lambda-hat (ratio of multiplicities),
// coverage-corrected containment, calibrated ANI (model B, M15-9),
// two-regime rule, detection rule, conformal 90% CI.
#pragma once
#include <algorithm>
#include <cmath>
#include <array>
#include <cstdint>
#include <string>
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

// Conformal 90% CI table (results/ci_table.tsv, 19 communities, 2026-12-30).
// Rows: est band {>=95, 85-95, <85} x assigned band {>=600, 150-600, <150}.
// Interval = [est - q_hi, est - q_lo].
struct CiRow { double q_lo, q_hi; };
constexpr CiRow CI_TABLE[3][3] = {
    {{-1.22, 0.65}, {-1.19, 0.61}, {-1.19, 0.61}},
    {{-3.88, -0.27}, {-5.03, -0.35}, {-5.07, -0.28}},
    {{-6.66, 0.63}, {-4.62, 0.86}, {-7.33, 0.64}},
};
inline CiRow ci_lookup(double est, int assigned) {
    int ei = est >= 95 ? 0 : (est >= 85 ? 1 : 2);
    int ki = assigned >= 600 ? 0 : (assigned >= 150 ? 1 : 2);
    return CI_TABLE[ei][ki];
}

struct GenomeResult {
    std::string name;
    size_t sketch = 0;
    int matched = 0, assigned = 0;
    double cont = 0, lambda = NAN, corr_cont = NAN;
    double div = NAN, div_raw = NAN, delta = 0, naive = NAN, cal = NAN, est = NAN;
    double ci_lo = NAN, ci_hi = NAN;
    double abundance = 0;  // sequence abundance (%), lambda * total_nt mass
    uint64_t total_nt = 0;
};

class Profiler {
public:
    int k_ = 9;
    bool err_correct_ = true;
    int min_assigned_ = DET_MIN_ASSIGNED;
    double min_naive_ = DET_MIN_NAIVE;
    mutable double delta_estimated_ = 0;
    std::vector<std::string> names_;
    std::vector<uint64_t> gtotal_nt_;
    std::vector<size_t> gsketch_;
    // flat index sorted by key
    std::vector<uint64_t> ekey_, eback_;
    std::vector<uint32_t> egid_;
    // unique keys + offsets
    std::vector<uint64_t> ukey_;
    std::vector<uint32_t> uoff_;

    void add_genome(const std::string& name, const Sketch& s) {
        if (names_.empty()) k_ = s.k;
        else if (s.k != k_) throw std::runtime_error("k mismatch in DB");
        uint32_t gid = static_cast<uint32_t>(names_.size());
        names_.push_back(name);
        gtotal_nt_.push_back(s.total_nt);
        gsketch_.push_back(s.keys.size());
        for (size_t i = 0; i < s.keys.size(); ++i) {
            ekey_.push_back(s.keys[i]);
            eback_.push_back(s.backings[i]);
            egid_.push_back(gid);
        }
    }

    void finalize() {
        std::vector<size_t> order(ekey_.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(),
                  [&](size_t a, size_t b) { return ekey_[a] < ekey_[b]; });
        std::vector<uint64_t> k2(ekey_.size()), b2(ekey_.size());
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
        std::vector<std::array<uint64_t, 3>> rb(nu);
        std::vector<uint8_t> rbn(nu, 0);

        read_fasta(reads_path, [&](const std::string&, const std::string& seq) {
            scan_sixframe(seq, k_, [&](uint64_t key, uint64_t back) {
                long u = ufind(key);
                if (u < 0) return;
                ++mult[u];
                auto& arr = rb[u];
                uint8_t& n = rbn[u];
                for (int i = 0; i < n; ++i)
                    if (arr[i] == back) return;
                if (n < 3) arr[n++] = back;
            });
        });

        const size_t ng = names_.size();
        // pass 1: matched counts + per-(entry) min-ham cached via recompute later
        std::vector<int> matched(ng, 0);
        for (size_t u = 0; u < nu; ++u) {
            if (!mult[u]) continue;
            for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e)
                ++matched[egid_[e]];
        }
        // pass 2: winner per unique key (min ham; tie -> larger matched count)
        std::vector<int32_t> winner(nu, -1);
        std::vector<int> wham(nu, 0);
        for (size_t u = 0; u < nu; ++u) {
            if (!mult[u]) continue;
            int best_h = 1 << 30;
            int32_t best_g = -1;
            for (uint32_t e = uoff_[u]; e < uoff_[u + 1]; ++e) {
                int h = 1 << 30;
                for (int i = 0; i < rbn[u]; ++i)
                    h = std::min(h, backing_hamming(rb[u][i], eback_[e], k_));
                uint32_t g = egid_[e];
                if (h < best_h || (h == best_h && best_g >= 0 &&
                                   matched[g] > matched[best_g])) {
                    best_h = h;
                    best_g = static_cast<int32_t>(g);
                }
            }
            winner[u] = best_g;
            wham[u] = best_h;
        }
        // pass 3: assigned stats per genome, Hamming stratified by multiplicity
        // (multiplicity-1 keys carry read-error contamination that min-Hamming
        // cannot remove; see notes/hamming-error-correction.md)
        std::vector<int> assigned(ng, 0), n1(ng, 0), n2(ng, 0);
        std::vector<int> nm1(ng, 0), nm2p(ng, 0);
        std::vector<long long> hamsum_m1(ng, 0), hamsum_m2p(ng, 0);
        for (size_t u = 0; u < nu; ++u) {
            int32_t g = winner[u];
            if (g < 0) continue;
            ++assigned[g];
            if (mult[u] == 1) {
                ++nm1[g];
                hamsum_m1[g] += wham[u];
                ++n1[g];
            } else {
                ++nm2p[g];
                hamsum_m2p[g] += wham[u];
                if (mult[u] == 2) ++n2[g];
            }
        }
        // sample-level contamination delta: pooled per-site divergence gap
        // between the strata on genomes well-covered in both
        double dnum = 0, dden = 0;
        for (size_t g = 0; g < ng; ++g) {
            if (nm1[g] >= 100 && nm2p[g] >= 100) {
                double d1 = static_cast<double>(hamsum_m1[g]) / (nm1[g] * 3.0 * k_);
                double d2 = static_cast<double>(hamsum_m2p[g]) / (nm2p[g] * 3.0 * k_);
                double w = std::min(nm1[g], nm2p[g]);
                dnum += w * (d1 - d2);
                dden += w;
            }
        }
        double delta = (dden > 0 && err_correct_) ? std::max(dnum / dden, 0.0) : 0.0;
        delta_estimated_ = delta;

        std::vector<GenomeResult> out;
        double mass_total = 0;
        for (size_t g = 0; g < ng; ++g) {
            if (assigned[g] < min_assigned_) continue;
            if (static_cast<double>(assigned[g]) / std::max(matched[g], 1)
                    < DET_MIN_AFRAC) continue;
            GenomeResult r;
            r.name = names_[g];
            r.sketch = gsketch_[g];
            r.matched = matched[g];
            r.assigned = assigned[g];
            r.total_nt = gtotal_nt_[g];
            r.cont = static_cast<double>(matched[g]) / gsketch_[g];
            const double sites = assigned[g] * 3.0 * k_;
            r.div_raw = static_cast<double>(hamsum_m1[g] + hamsum_m2p[g]) / sites;
            double ham_corr = static_cast<double>(hamsum_m2p[g])
                + std::max(static_cast<double>(hamsum_m1[g])
                           - delta * nm1[g] * 3.0 * k_, 0.0);
            r.div = ham_corr / sites;
            r.delta = delta;
            r.naive = 100.0 * (1.0 - r.div);
            if (r.naive < min_naive_) continue;
            if (n1[g] >= 5 && n2[g] >= 3)
                r.lambda = 2.0 * n2[g] / n1[g];
            double acont = static_cast<double>(assigned[g]) / gsketch_[g];
            if (!std::isnan(r.lambda) && r.lambda > 0)
                r.corr_cont = std::min(acont / (1.0 - std::exp(-r.lambda)), 1.0);
            if (!std::isnan(r.corr_cont) && r.corr_cont > 0)
                r.cal = CAL_B0 + CAL_B1 * r.naive + CAL_B2 * r.div * r.div
                        + CAL_B3 * std::log10(r.corr_cont);
            if (std::isnan(r.cal)) continue;  // matches Python production rule
            r.est = (!std::isnan(r.corr_cont) && r.corr_cont >= 0.8) ? r.naive : r.cal;
            CiRow ci = ci_lookup(r.est, r.assigned);
            r.ci_lo = r.est - ci.q_hi;
            r.ci_hi = r.est - ci.q_lo;
            double lam = std::isnan(r.lambda)
                             ? -std::log(std::max(1.0 - r.cont, 1e-6))
                             : r.lambda;
            r.abundance = lam * static_cast<double>(r.total_nt);
            mass_total += r.abundance;
            out.push_back(std::move(r));
        }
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
