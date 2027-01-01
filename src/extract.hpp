// Metamer extraction: stranded CDS scanning and six-frame read scanning.
// A metamer is (key, backing): key = k reduced-alphabet residues packed
// 4 bits each (first residue in the highest bits), backing = Metabuli's
// per-amino-acid codon index packed in 3 bits per residue. Windows containing a non-ACGT codon are
// skipped (reset-on-N, as in Metabuli and the Python prototype).
#pragma once
#include <cstdint>
#include <string>
#include "codon.hpp"

namespace msk {

struct ExtractParams {
    int k = 9;
};

// Emit (key, backing) for every valid k-codon window of a stranded CDS.
template <typename Fn>
void scan_cds(const std::string& seq, int k, Fn&& emit) {
    const auto& c2g = codon2group();
    const uint64_t key_mask = (k * 4 < 64) ? ((1ULL << (4 * k)) - 1) : ~0ULL;
    const uint64_t back_mask = (k * 3 < 64) ? ((1ULL << (3 * k)) - 1) : ~0ULL;
    uint64_t key = 0, back = 0;
    int run = 0;
    const size_t n_codon = seq.size() / 3;
    for (size_t i = 0; i < n_codon; ++i) {
        int b1 = nt2code(seq[3 * i]);
        int b2 = nt2code(seq[3 * i + 1]);
        int b3 = nt2code(seq[3 * i + 2]);
        if (b1 < 0 || b2 < 0 || b3 < 0) {
            run = 0;
            key = back = 0;
            continue;
        }
        int packed = (b1 << 4) | (b2 << 2) | b3;
        key = ((key << 4) | static_cast<uint64_t>(c2g[packed])) & key_mask;
        back = ((back << 3) | codon2index()[packed]) & back_mask;
        if (++run >= k) emit(key, back);
    }
}

inline std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (auto& c : r) {
        switch (c) {
            case 'A': case 'a': c = 'T'; break;
            case 'C': case 'c': c = 'G'; break;
            case 'G': case 'g': c = 'C'; break;
            case 'T': case 't': c = 'A'; break;
            default: c = 'N';
        }
    }
    return r;
}

// Six-frame scan of an (unstranded) read.
template <typename Fn>
void scan_sixframe(const std::string& seq, int k, Fn&& emit) {
    const std::string rc = revcomp(seq);
    for (const std::string* s : {&seq, &rc})
        for (int off = 0; off < 3; ++off)
            if (static_cast<int>(s->size()) - off >= 3 * k)
                scan_cds(s->substr(off), k, emit);
}

// Stop codons (group X) in one frame of a sequence.
inline int frame_stops(const std::string& s, int off) {
    const auto& c2g = codon2group();
    const int8_t stop = static_cast<int8_t>(symbols().find('X'));
    int n = 0;
    for (size_t i = off; i + 2 < s.size(); i += 3) {
        int b1 = nt2code(s[i]), b2 = nt2code(s[i + 1]), b3 = nt2code(s[i + 2]);
        if (b1 < 0 || b2 < 0 || b3 < 0) continue;
        if (c2g[(b1 << 4) | (b2 << 2) | b3] == stop) ++n;
    }
    return n;
}

// Six-frame scan with a stop-codon prefilter: frames with > max_stops stop
// codons are almost surely non-coding (wrong frame); a true coding frame of a
// 150 bp read has ~0 stops (<=2 if it spans a gene boundary), a random frame
// ~2.3. Skipped-frame count is reported via the counters.
template <typename Fn>
void scan_sixframe_filtered(const std::string& seq, int k, int max_stops,
                            long& frames_scanned, long& frames_skipped,
                            Fn&& emit) {
    const std::string rc = revcomp(seq);
    for (const std::string* s : {&seq, &rc})
        for (int off = 0; off < 3; ++off) {
            if (static_cast<int>(s->size()) - off < 3 * k) continue;
            if (frame_stops(*s, off) > max_stops) {
                ++frames_skipped;
                continue;
            }
            ++frames_scanned;
            scan_cds(s->substr(off), k, emit);
        }
}

// Hamming distance between two packed backings over n codons.
inline int backing_hamming(uint64_t key, uint64_t a, uint64_t b, int k) {
    int h = 0;
    const auto& gc = group_codons();
    for (int i = 0; i < k; ++i) {
        const int sh = 4 * (k - 1 - i);
        const int g = (key >> sh) & 15;
        const int c1 = gc[g][(a >> (3 * (k - 1 - i))) & 7];
        const int c2 = gc[g][(b >> (3 * (k - 1 - i))) & 7];
        h += (((c1 >> 4) & 3) != ((c2 >> 4) & 3)) +
             (((c1 >> 2) & 3) != ((c2 >> 2) & 3)) +
             ((c1 & 3) != (c2 & 3));
    }
    return h;
}

// Per-codon-position Hamming: position p in {0,1,2} (1st..3rd codon base).
inline int backing_hamming_pos(uint64_t key, uint64_t a, uint64_t b, int k, int p) {
    int h = 0;
    const auto& gc = group_codons();
    for (int i = 0; i < k; ++i) {
        const int g = (key >> (4 * (k - 1 - i))) & 15;
        const int c1 = gc[g][(a >> (3 * (k - 1 - i))) & 7];
        const int c2 = gc[g][(b >> (3 * (k - 1 - i))) & 7];
        h += ((c1 >> (2 * (2 - p))) & 3) != ((c2 >> (2 * (2 - p))) & 3);
    }
    return h;
}

// Preserve the old raw-nucleotide canonical backing choice. Metabuli's
// relative codon indices are not in nucleotide sort order.
inline bool backing_lex_less(uint64_t key, uint32_t a, uint32_t b, int k) {
    const auto& gc = group_codons();
    for (int i = 0; i < k; ++i) {
        const int g = (key >> (4 * (k - 1 - i))) & 15;
        const int ca = gc[g][(a >> (3 * (k - 1 - i))) & 7];
        const int cb = gc[g][(b >> (3 * (k - 1 - i))) & 7];
        if (ca != cb) return ca < cb;
    }
    return false;
}

}  // namespace msk
