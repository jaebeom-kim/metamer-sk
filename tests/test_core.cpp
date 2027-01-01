// Hand-checked unit tests mirroring the Python prototype's test_metamer.py,
// adapted to the reduced 16-symbol alphabet (the pinned configuration).
#include <cassert>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "extract.hpp"
#include "sketch.hpp"

using namespace msk;

static std::string unpack_key(uint64_t key, int k) {
    std::string s(k, '?');
    for (int i = k - 1; i >= 0; --i) {
        s[i] = symbols()[key & 0xF];
        key >>= 4;
    }
    return s;
}

static std::string unpack_backing(uint64_t b, int k) {
    std::string s(3 * k, '?');
    for (int i = 3 * k - 1; i >= 0; --i) {
        s[i] = code2nt(static_cast<int>(b & 3));
        b >>= 2;
    }
    return s;
}

static std::map<std::string, std::set<std::string>> collect(const std::string& seq, int k) {
    std::map<std::string, std::set<std::string>> out;
    scan_cds(seq, k, [&](uint64_t key, uint64_t back) {
        out[unpack_key(key, k)].insert(unpack_backing(back, k));
    });
    return out;
}

int main() {
    // translation via groups: ATG(M->L) GCT(A) CGT(R) AAT(N) GAT(D) -> "LARND"
    auto m = collect("ATGGCTCGTAATGAT", 3);
    assert(m.size() == 3);
    assert(m.count("LAR") && m.count("ARN") && m.count("RND"));
    assert(*m["LAR"].begin() == "ATGGCTCGT");

    // stop codon is a residue (X), group table: TAA -> X
    auto ms = collect("ATGGCTTAA", 3);
    assert(ms.size() == 1 && ms.count("LAX"));

    // reduced groups: CAA(Q->E), GTT(V->I), TGG(W->F)
    auto mg = collect("CAAGTTTGG", 3);
    assert(mg.count("EIF"));

    // invalid codon resets the window: ATG GCT CGN AAT GAT TGT -> only "NDC"
    auto mn = collect("ATGGCTCGNAATGATTGT", 3);
    assert(mn.size() == 1 && mn.count("NDC"));

    // trailing partial codon truncated
    auto mt = collect("ATGGCTCGTAATGATGC", 3);
    assert(mt.size() == 3 && mt.count("LAR"));

    // Hamming on packed backings
    {
        uint64_t k1 = 0, b1 = 0, k2 = 0, b2 = 0;
        scan_cds("ATGGCTCGT", 3, [&](uint64_t k, uint64_t b) { k1 = k; b1 = b; });
        scan_cds("ATGGCCCGC", 3, [&](uint64_t k, uint64_t b) { k2 = k; b2 = b; });
        assert(k1 == k2);  // same AA groups (L A R)
        assert(backing_hamming(k1, b1, b2, 3) == 2);
        assert(backing_hamming_pos(k1, b1, b2, 3, 0) == 0);
        assert(backing_hamming_pos(k1, b1, b2, 3, 1) == 0);
        assert(backing_hamming_pos(k1, b1, b2, 3, 2) == 2);
        // positions 1 vs 3: ATGGCTCGT vs ATGACTAGT -> 2 mismatches at pos 1
        uint64_t b3 = 0;
        uint64_t k3 = 0;
        scan_cds("ATGACTAGT", 3, [&](uint64_t k, uint64_t b) { k3 = k; b3 = b; });
        assert(backing_hamming(k1, b1, b3, 3) == 2);
        assert(backing_hamming_pos(k1, b1, b3, 3, 0) == 2);
    }

    // six-frame: forward frame 0 gives LAR; rc(ATGGCTCGT)=ACGAGCCAT -> TSH
    {
        std::set<std::string> keys;
        scan_sixframe("ATGGCTCGT", 3, [&](uint64_t k, uint64_t) {
            keys.insert(unpack_key(k, 3));
        });
        assert(keys.count("LAR"));
        assert(keys.count("TSH"));
    }

    // sketch roundtrip + full-set compare on synthetic sequences
    {
        FILE* f = std::fopen("/tmp/msk_test_a.fna", "w");
        std::fprintf(f, ">a\nATGGCTCGTAATGATTGTCAAGAA\n");
        std::fclose(f);
        f = std::fopen("/tmp/msk_test_b.fna", "w");
        std::fprintf(f, ">b\nATGGCCCGTAATGATTGTCAAGAG\n");
        std::fclose(f);
        Sketch a = sketch_cds("/tmp/msk_test_a.fna", 3, 1);
        Sketch b = sketch_cds("/tmp/msk_test_b.fna", 3, 1);
        a.save("/tmp/msk_test_a.msk");
        Sketch a2 = Sketch::load("/tmp/msk_test_a.msk");
        assert(a2.keys == a.keys && a2.backings == a.backings);
        CompareResult r = compare(a, b);
        assert(r.n1 == 6 && r.n2 == 6);     // 8 codons -> 6 windows, all distinct
        assert(r.shared == 6);              // same group sequence
        assert(r.containment == 1.0);
        // mismatches: codon2 T->C (pos3) and codon8 A->G (pos3)
        // windows covering codon2: 1..2 ; covering codon8: 6 ; each 1 mismatch...
        // verify against brute force instead of hand count:
        long long ham = 0;
        for (size_t i = 0; i < a.keys.size(); ++i)
            ham += backing_hamming(a.keys[i], a.backings[i], b.backings[i], 3);
        assert(static_cast<double>(ham) / r.shared == r.mean_ham);
        assert(r.pos_frac[2] == 1.0);       // all mismatches at codon position 3
    }

    std::printf("all C++ core tests passed\n");
    return 0;
}
