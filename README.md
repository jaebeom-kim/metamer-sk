# metamer-sk

C++17 implementation of metamer FracMinHash sketching — the production port
of the validated Python prototype in `../src/` (see `../results/REPORT.md`).

**Scope (the honest bar — see `../notes/limitations.md` for evidence):**
calibrated genome-vs-genome coding ANI **55–100**; read profiling of
organisms with a reference relative at **≥ 75 coding ANI**, coverage
**≥ ~0.2×**, rare-under-abundant congener ratios to **300:1** (1000:1 with
the c=100 configuration). Outside these bounds the tool refuses to report or
labels output uncalibrated; performance there is not claimed. (For
comparison: sylph states ≥ ~94% ANI.)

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

## Profile command

```
metamer-sk profile -d <dir of .msk> -r reads.fasta > profile.tsv
```

Port of `../src/profile_metamers.py` + the production rules from the
benchmark pushes: six-frame read scanning, λ̂ via ratio-of-multiplicities,
key assignment via `--assign wta|em|backing|bem` — winner-take-all (default),
EM per key, hard per-backing routing, or **bem = EM per backing
(recommended)**: each distinct DNA version of a key gets its own soft
responsibilities, so reads from different organisms sharing an AA key can
flow to different genomes; best rare-congener ANI and fewest false positives
(REPORT.md Pushes R/U/V),
calibrated ANI (model B, M15-9), two-regime estimator (naive Hamming ANI when
corrected containment ≥ 0.8), pre-registered detection rule
(assigned ≥ 50 ∧ afrac ≥ 0.15 ∧ est-ANI ≥ 75), and the conformal 90% CI
table from Push M baked in (`results/ci_table.tsv`).

End-to-end validation on benchmark community s7 (400k reads vs all 3,274
reference genomes): all 12 truth members detected, every 90% CI covers its
truth (including a stand-in at true ANI ~81.7 where skani cannot align),
background FPs removed by the ANI floor; estimates agree with the Python
profiler within FracMinHash sampling error (hashes differ by design).
Runtime: DB build 60 s for 3,274 genomes on 8 cores (Python: ~2.5 h);
profiling 23 s single-threaded (Python: ~2.5 min).

Additional profile options: `--genus-map <tsv>` (genome→genus; enables
genus-level aggregated detections — `level` column: `genome`/`genus`/
`variant`), `-t N` (threaded read scan, byte-identical), `--no-variants`,
`--no-err-correction`, `--min-assigned`, `--min-ani`, `--min-afrac`,
`--min-clearwins`. Reads may be FASTA or FASTQ, plain or gzipped.
Detection rule: `assigned ≥ 50 ∧ naive-ANI ≥ 75 ∧ (afrac ≥ 0.15 ∨
clear-wins ≥ 50)` — clear wins are keys won strictly at Hamming ≤ 1, which
rescues rare members hidden under abundant congeners (validated to 300:1).
`est_corr` is the read-side bias-corrected ANI; 90% CIs are conformal,
stratified by evidence path (OVERNIGHT2-REPORT.md Phases 1–2).
`corr_cont` doubles as a gene-content readout (validated ±0.06): high ANI
with low corr_cont means the organism lacks part of the reference's gene
content (reduced genome / contamination), not that it is diverged.
`--frame-filter N` (opt-in) skips read frames with >N stop codons for ~2×
speed at a small accuracy cost — see OVERNIGHT2-REPORT.md Phase 5 before
enabling. **Variant
rows** report hidden congeners under dominant detections from unexplained
secondary DNA backings (Phase 3): est is an upper bound (biased high when
the host is deeply covered), CIs intentionally NaN. Reference DB
construction handles translation-table-4 lineages upstream
(`../src/prodigal_table_select_pyro.py`); read-error contamination is
corrected via multiplicity stratification (REPORT.md Pushes O/P/R/S).

## Not yet implemented

- Multi-threading; single-file sketch DB container; nearest-sibling ANI
  column for genus-level rows.
