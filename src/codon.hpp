// Codon tables for the metamer-sk pinned configuration (M15-9):
// standard genetic code reduced to 15 amino-acid groups + stop (16 symbols,
// 4 bits/residue). Semantics identical to the validated Python prototype
// (src/metamer.py in the parent repo): groups QE, IV, ML, FYW; stop = X;
// all other amino acids keep their own group.
#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace msk {

// 2-bit nucleotide codes; numeric order == lexicographic order (A<C<G<T),
// so packed-backing comparisons reproduce string comparisons.
inline int nt2code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
inline char code2nt(int x) { return "ACGT"[x & 3]; }

// Reduced 16-symbol alphabet, sorted (matches the Python prototype's order):
// A C D E F G H I K L N P R S T X  ->  codes 0..15
inline const std::string& symbols() {
    static const std::string s = "ACDEFGHIKLNPRSTX";
    return s;
}

namespace detail {
// Standard genetic code over codon index (b1*16 + b2*4 + b3 with T,C,A,G
// ordering as in the classic table string).
inline const char* aa64() {
    return "FFLLSSSSYY**CC*W"
           "LLLLPPPPHHQQRRRR"
           "IIIMTTTTNNKKSSRR"
           "VVVVAAAADDEEGGGG";
}
inline char reduce(char aa) {
    switch (aa) {
        case 'Q': case 'E': return 'E';
        case 'I': case 'V': return 'I';
        case 'M': case 'L': return 'L';
        case 'F': case 'Y': case 'W': return 'F';
        case '*': return 'X';
        default: return aa;
    }
}
}  // namespace detail

// codon (packed 6-bit ACGT order: b1<<4 | b2<<2 | b3) -> 4-bit group code
//
// Optional TGA_AS_TRP build: map TGA to the Trp group (FYW) everywhere
// instead of the stop group. Rationale: table-4 lineages (Mollicutes) read
// TGA as Trp, but the sample side cannot know a reference's table; mapping
// TGA consistently on both sides restores read/reference key agreement for
// table-4 genomes at the cost of terminal-stop semantics for standard-code
// genomes (one codon per gene). See ../notes/translation-table-issue.md.
inline const std::array<int8_t, 64>& codon2group() {
    static const std::array<int8_t, 64> table = [] {
        std::array<int8_t, 64> t{};
        const std::string tcag = "TCAG";
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4; ++k) {
                    char aa = detail::aa64()[16 * i + 4 * j + k];
                    char g = detail::reduce(aa);
                    int b1 = nt2code(tcag[i]);
                    int b2 = nt2code(tcag[j]);
                    int b3 = nt2code(tcag[k]);
                    t[(b1 << 4) | (b2 << 2) | b3] =
                        static_cast<int8_t>(symbols().find(g));
                }
#ifdef TGA_AS_TRP
        t[(nt2code('T') << 4) | (nt2code('G') << 2) | nt2code('A')] =
            static_cast<int8_t>(symbols().find('F'));
#endif
        return t;
    }();
    return table;
}

// Metabuli's reduced-alphabet codon order. A backing stores the index in
// this per-group list (3 bits), not the raw 6-bit nucleotide codon.
inline const std::array<std::array<uint8_t, 8>, 16>& group_codons() {
    static const std::array<std::array<uint8_t, 8>, 16> t = [] {
        std::array<std::array<uint8_t, 8>, 16> x{};
        const std::array<std::vector<std::string>, 16> lists = {{
            {"GCT","GCC","GCA","GCG"}, {"TGT","TGC"},
            {"GAT","GAC"}, {"CAA","CAG","GAA","GAG"},
            {"TTT","TTC","TAT","TAC","TGG"}, {"GGT","GGC","GGA","GGG"},
            {"CAT","CAC"}, {"ATT","ATC","ATA","GTT","GTC","GTA","GTG"},
            {"AAA","AAG"}, {"ATG","TTA","TTG","CTT","CTC","CTA","CTG"},
            {"AAT","AAC"}, {"CCT","CCC","CCA","CCG"},
            {"CGT","CGC","CGA","CGG","AGA","AGG"},
            {"TCT","TCC","TCA","TCG","AGT","AGC"},
            {"ACT","ACC","ACA","ACG"}, {"TAA","TAG","TGA"}
        }};
        for (size_t g = 0; g < lists.size(); ++g)
            for (size_t i = 0; i < lists[g].size(); ++i) {
                const auto& c = lists[g][i];
                x[g][i] = static_cast<uint8_t>((nt2code(c[0]) << 4) |
                                               (nt2code(c[1]) << 2) | nt2code(c[2]));
            }
        return x;
    }();
    return t;
}

inline const std::array<uint8_t, 64>& codon2index() {
    static const std::array<uint8_t, 64> t = [] {
        std::array<uint8_t, 64> x{};
        const std::array<std::vector<std::string>, 16> lists = {{
            {"GCT","GCC","GCA","GCG"}, {"TGT","TGC"},
            {"GAT","GAC"}, {"CAA","CAG","GAA","GAG"},
            {"TTT","TTC","TAT","TAC","TGG"}, {"GGT","GGC","GGA","GGG"},
            {"CAT","CAC"}, {"ATT","ATC","ATA","GTT","GTC","GTA","GTG"},
            {"AAA","AAG"}, {"ATG","TTA","TTG","CTT","CTC","CTA","CTG"},
            {"AAT","AAC"}, {"CCT","CCC","CCA","CCG"},
            {"CGT","CGC","CGA","CGG","AGA","AGG"},
            {"TCT","TCC","TCA","TCG","AGT","AGC"},
            {"ACT","ACC","ACA","ACG"}, {"TAA","TAG","TGA"}
        }};
        for (size_t g = 0; g < lists.size(); ++g)
            for (size_t i = 0; i < lists[g].size(); ++i) {
                const auto& c = lists[g][i];
                const uint8_t packed = static_cast<uint8_t>((nt2code(c[0]) << 4) |
                    (nt2code(c[1]) << 2) | nt2code(c[2]));
                x[packed] = static_cast<uint8_t>(i);
            }
        return x;
    }();
    return t;
}

}  // namespace msk
