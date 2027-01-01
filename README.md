# metamer-sk

C++17 implementation of metamer FracMinHash sketching for coding-ANI
estimation and metagenomic profiling. A **metamer** is a k-mer that jointly
encodes amino acids (for matching) and the underlying codons (for DNA-level
Hamming distance): matching at the amino-acid level keeps sensitivity at low
ANI, and the Hamming distance of the codon "backing" recovers nucleotide
resolution. This is the production port of a validated Python prototype; the
prototype, benchmarks, calibration data, and full reports live in the
companion **metamer-sketch** research repo.

**Scope (the honest bar — evidence in metamer-sketch `notes/limitations.md`):**
calibrated genome-vs-genome coding ANI **55–100**; read profiling of
organisms with a reference relative at **≥ 75 coding ANI**, coverage
**≥ ~0.2×**, rare-under-abundant congener ratios to **300:1** (1000:1 with
the c=100 configuration). Outside these bounds the tool refuses to report or
labels output uncalibrated; performance there is not claimed. (For
comparison: sylph states ≥ ~94% ANI.)

Pinned configuration: **M15-9** — amino-acid 9-mers over the 16-symbol
reduced alphabet (groups QE, IV, ML, FYW; stop = X), with the **27-nt codon
backing** carried as payload. Matching is on the AA key; the FracMinHash hash
is computed on the AA key only (co-sampling; the codon payload is used solely
for Hamming comparison).

## Layout

- `src/codon.hpp` — genetic code + reduced-alphabet tables (semantics
  identical to the Python prototype; cross-validated).
- `src/extract.hpp` — CDS and six-frame scanning; metamer = 36-bit packed key
  (4 bits/residue) + 27-bit Metabuli-relative codon-index backing (3 bits per
  residue); reset-on-N; backing Hamming decodes the codon indices with the AA key.
- `src/sketch.hpp` — FracMinHash (splitmix64 on the key, keep if
  hash ≤ 2⁶⁴/c), binary sketch format, sorted-merge compare. Default sketches
  keep one minimum Metabuli codon-index backing per key. `--multi` keeps
  each distinct backing for every sampled key and compares each shared key by
  its minimum backing-pair Hamming distance. Multi-backing sketches are for
  genome-pair comparison; `index` and `profile` currently accept single-backing
  sketches only.
- `src/profile.hpp` — read profiler: assignment modes, calibration,
  error correction, detection and rescue rules, conformal CIs.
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
metamer-sk sketch -i genome.cds.fna -o genome.msk [-c 200] [-k 9] [-t N] [--multi]
metamer-sk compare a.msk b.msk [-t N] # TSV: n1 n2 shared containment mean_ham
                                     #      persite_div pos1/2/3_frac
metamer-sk index sketches/ -o db.mskdb [-t N] # single-file DB (+ sanity report:
                                         # density outliers, duplicate sketches)
metamer-sk profile -d db.mskdb -r reads.fq.gz --assign bem \
    [--genus-map map.tsv] [-t N] [--err-rate EPS] > profile.tsv
```

`sketch` also accepts `-t N`; its default is one thread. On AppleClang,
OpenMP is enabled when CMake finds `libomp`. If needed, pass the compiler and
library hints used by Metabuli's macOS build, for example
`-DOpenMP_CXX_FLAGS="-Xpreprocessor -fopenmp -I<libomp>/include"`
`-DOpenMP_CXX_LIB_NAMES=omp -DOpenMP_omp_LIBRARY=<libomp>/lib/libomp.a`.
Without OpenMP, all commands still build and `-t` runs serially.

`-d` accepts either a directory of `.msk` sketches or a `db.mskdb` container.
Reads may be FASTA or FASTQ, plain or gzipped. Gene calling for reference
sketches is external (Prodigal/pyrodigal `-p single -d`), as in the
prototype; translation-table-4 lineages are handled upstream during DB
construction (see metamer-sketch `src/prodigal_table_select_pyro.py`).

## Profile command

Six-frame read scanning; λ̂ via ratio-of-multiplicities (mean-multiplicity
fallback at high coverage); key assignment via
`--assign wta|em|backing|bem` — winner-take-all (default), EM per key, hard
per-backing routing, or **bem = EM per backing (recommended)**: each distinct
DNA version of a key gets its own soft responsibilities, so reads from
different organisms sharing an AA key can flow to different genomes; best
rare-congener ANI and fewest false positives. Calibrated ANI (model B,
M15-9), two-regime estimator (naive Hamming ANI when corrected containment
≥ 0.8), read-side bias correction (`est_corr` column), and conformal 90% CIs
stratified by evidence path baked in.

**Detection rule (shipped):** `assigned ≥ 50 ∧ naive-ANI ≥ 75 ∧
est_corr ≥ 75 ∧ (afrac ≥ 0.15 ∨ clear-wins ≥ 50)`. Clear wins are keys won
strictly at Hamming ≤ 1, which rescues rare members hidden under abundant
congeners (validated to 300:1). Tunable via `--min-assigned`, `--min-ani`,
`--min-afrac`, `--min-clearwins`.

**Taxonomic rescue hierarchy** (needs `--genus-map`, a 4-column TSV:
`genome<TAB>genus<TAB>family<TAB>species`; the `level` column then reports
`genome`/`species`/`genus`/`variant`):

- *Species rows* pool all same-species reference genomes before gating
  (pooled naive ≥ 80 ∧ clear-wins ≥ 5). This recovers organisms whose
  evidence is split across many near-identical reference assemblies —
  e.g. GTDB carries ~140 *E. coli* genomes, and no single one passes alone.
- *Genus rows* rescue novel species of a known genus (same gate), with
  family-echo suppression so one organism cannot surface echoes in sibling
  genera or families.
- *Variant rows* report hidden congeners under dominant detections from
  unexplained secondary DNA backings: `est` is an upper bound (biased high
  when the host is deeply covered), CIs intentionally NaN. Disable with
  `--no-variants`.

**Error correction and real data.** Read-error contamination of the Hamming
signal is corrected via multiplicity stratification (disable with
`--no-err-correction`). On real data with redundant references this internal
estimate absorbs strain-vs-reference divergence and over-corrects (23×
inflated on a Zymo mock run); for real samples, measure the run's error rate
with a reference-free estimator (e.g. skiver) and pass it as
`--err-rate <eps>`, which sets the correction to ε·p_syn directly.

**Other.** `corr_cont` doubles as a gene-content readout (validated ±0.06):
high ANI with low corr_cont means the organism lacks part of the reference's
gene content (reduced genome / contamination), not that it is diverged.
`--frame-filter N` (opt-in) skips read frames with > N stop codons for ~2×
speed at a small accuracy cost. `-t N` threads the read scan
(byte-identical output).

## Validation status

- Unit tests: pass.
- Exact cross-validation vs the Python reference at c=1 on a real
  same-genus pair (1.37M vs 1.43M keys): all nine statistics identical
  to 6 decimals.
- Performance (M1-class laptop): sketch a 2 Mb genome at c=200 in ~0.1 s
  (37 KB sketch); compare two sketches in ~13 ms; DB build 60 s for 3,274
  genomes on 8 cores (Python: ~2.5 h); profiling a 400k-read community in
  23 s single-threaded (Python: ~2.5 min).
- End-to-end on benchmark community s7 (400k reads vs 3,274 reference
  genomes): all 12 truth members detected, every 90% CI covers its truth
  (including a stand-in at true ANI ~81.7 where skani cannot align).
- 22-community head-to-head vs sylph (within the declared scope):
  completeness 0.996 vs 0.700, purity 0.969 vs 1.000, abundance L1 0.270
  vs 0.612.
- Real data (Zymo mock, ERR2984773, 8.8M MiSeq reads): 8/8 bacteria
  recovered, including the absent *S. aureus* detected via its nearest
  reference relative at est. ANI 88.5 (literature ~88). Known limits
  (quantified in the metamer-sketch reports): stand-in abundances
  undercount, species-row λ̂ undercounts ~2×.

## Not yet implemented

- Nearest-sibling ANI column for genus-level rows.
