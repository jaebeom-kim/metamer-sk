# metamer-sk

C++17 implementation of metamer FracMinHash sketching — the production port
of the validated Python prototype in `../src/` (see `../results/REPORT.md`).

Pinned configuration: **M15-9** — amino-acid 9-mers over the 16-symbol
reduced alphabet (groups QE, IV, ML, FYW; stop = X), 21/24-nt codon backing
carried as payload. Matching is on the AA key; the FracMinHash hash is
computed on the AA key only (co-sampling; the codon payload is used solely
for Hamming comparison).

## Layout

- `src/codon.hpp` — genetic code + reduced-alphabet tables (semantics
  identical to the Python prototype; cross-validated).
- `src/extract.hpp` — CDS and six-frame scanning; metamer = 36-bit packed key
  (4 bits/residue) + 54-bit packed backing (2 bits/nt); reset-on-N;
  packed-backing Hamming (XOR + popcount) incl. per-codon-position masks.
- `src/sketch.hpp` — FracMinHash (splitmix64 on the key, keep if
  hash ≤ 2⁶⁴/c), one canonical backing per key (numeric = lexicographic min),
  binary sketch format, sorted-merge compare.
- `src/main.cpp` — CLI.
- `tests/test_core.cpp` — hand-checked unit tests mirroring the Python ones.

## Build & test

```
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/test_core
```

## Usage

```
metamer-sk sketch -i genome.cds.fna -o genome.msk [-c 200] [-k 9]
metamer-sk compare a.msk b.msk     # TSV: n1 n2 shared containment mean_ham
                                   #      persite_div pos1/2/3_frac
```

Gene calling is external (Prodigal `-p single -d`), as in the prototype.

## Validation status

- Unit tests: pass.
- Exact cross-validation vs the Python reference at c=1 on a real
  same-genus pair (1.37M vs 1.43M keys): all nine statistics identical
  to 6 decimals.
- Performance (M1-class laptop, single thread): sketch a 2 Mb genome at
  c=200 in ~0.1 s (37 KB sketch); compare two sketches in ~13 ms;
  full-set (c=1) sketch+compare of a genome pair in 1.8 s vs 8.4 s for
  the Python reference.

## Not yet implemented

- `profile` (reads vs sketch DB: six-frame scanning is in `extract.hpp`;
  needs DB container, λ̂ estimator, winner-take-all reassignment, calibrated
  ANI + conformal CI lookup — port of `../src/profile_metamers.py`).
- Multi-threading; sketch DB packing; translation-table 4 handling
  (see `../notes/translation-table-issue.md`).
