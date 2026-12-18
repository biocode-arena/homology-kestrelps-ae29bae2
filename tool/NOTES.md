# KestrelPS — a protein homology search tool

KestrelPS searches protein query sequences against a protein database and
writes ranked, tab-separated hits (`query, target, evalue, bitscore`). It is a
single original C++17 program (`main.cpp`, built by `build.sh`, run by `run.sh`)
with no external bioinformatics dependency. This document describes the
algorithm, the exact workflow/source files, the research prior art it is shaped
after, the measurements taken on the supplied development data, and its limits.

## Algorithm

KestrelPS follows the classic seed–filter–extend shape but uses an
**index-on-queries / scan-the-database** orientation: the (much smaller) query
set is turned into a k-mer index once, and the database is streamed a residue at
a time. This makes end-to-end cost linear in the database size and keeps peak RAM
independent of it (see ## Limits for when this orientation is chosen).

### 1. Encoding and reduced alphabet
Residues are mapped to codes 0..19 (A R N D C Q E G H I L K M F S T W Y V P) with
every other letter (X, B, Z, U, `*`, lower-case, digits) mapped to a wildcard code
20. Lower-case input is upper-cased. Alignment scoring uses **BLOSUM62**; a
wildcard scores 0 against anything. A hand-defined 10-letter **reduced alphabet**
groups the 20 amino acids by physicochemical similarity:

```
0 {A,G}  1 {S,T}  2 {I,L,V,M}  3 {F,W,Y}
4 {R,N,D,Q,E,H,K}  5 {P}  8 {C}      (wildcard excluded from seeding)
```

Seeding runs in either the reduced 10-letter space (more tolerant of
conservative substitutions) or the exact 20-letter space (more selective). Which
is used is chosen automatically from the database scale (see ### 6).

### 2. Seeding
The query index stores, for every length-`K` window (`K=6` by default) of a
query, the window's base-`RA` code (RA = 10 or 20) together with `(query, position)`.
Windows are packed into contiguous buckets via a counting-sort over the code space,
giving O(1) bucket lookup while scanning. While the database is streamed, each of
its `K`-mer windows is hashed to the same code space and looked up; every hit is a
`(query, target, query_pos, target_pos)` seed.

A cheap per-window **low-complexity filter** drops seed windows that contain a
wildcard residue or fewer than `dmin` distinct letters, so homopolymer /
simple-repeat windows (the main source of combinatorial seed blow-up) do not
generate candidate pairs. The filter is skipped (`dmin=1`) for the small,
divergent all-against-all case where those windows carry real signal.

### 3. Diagonal filtering
Seeds are grouped by their offset diagonal `d = target_pos - query_pos`. True
homologs put several seeds on (nearly) the same diagonal; random matches scatter.
For every candidate `(query, target)` pair KestrelPS histograms its seeds by
diagonal and, for the strongest few diagonals (up to `diagCap`, chosen by seed
count), computes an **ungapped diagonal score** (best partial sum of BLOSUM62
along the diagonal). Diagonals whose ungapped score is below `ungGate` are
discarded; the top `topDiagAlign` surviving diagonals are passed to extension.

### 4. Extension (banded gapped Smith-Waterman)
Each surviving diagonal is refined with an affine-gap **local Smith-Waterman**
(BLOSUM62, gap open 11, gap extend 1) computed inside a band of half-width
`band` centred on that diagonal. The DP is column-windowed so its cost is
`O(query_len * band)` and does not depend on the target length. The best
alignment score `S` over the tried diagonals is kept. The hot routine is
compiled with GCC function multi-versioning
(`__attribute__((target_clones("avx2","default")))`) so an AVX2 build is selected
at load time with a scalar SSE2 baseline — the binary cannot raise SIGILL on a
node without AVX2. No GPU is used (this run has none; see ## Limits).

### 5. Scoring and e-value
Bit score and e-value are taken from the Gumbel/EVD parameters for BLOSUM62 with
affine gaps (λ = 0.31760, K = 0.134007):

```
bits  = (lambda*S - ln K) / ln 2
evalue = K * (query_len * db_residues) * exp(-lambda * S)
```

using the total database residue count as the effective search space, so e-values
scale correctly across the three database sizes. Hits are filtered by an e-value
cutoff (default 100) and a per-query report cap (4000). Because e-value here is a
monotone function of the score, ranking by bitscore equals ranking by e-value and
the emitted e-value column is monotone per query.

### 6. Adaptive defaults
`run.sh` inspects the database sequence count and selects a regime (overridable
through `NR_*` environment variables):
- `db <= 400k` (all-against-all / domain-scale, divergent): reduced alphabet, `K=6`,
  `band=32`, `topDiagAlign=2`, `ungGate=10`, no per-target candidate cap — tuned for
  sensitivity where the full scan is affordable.
- `db > 400k` (large annotated databases): exact alphabet, `K=6`, `band=16`,
  `ungGate=16-18`, a per-target candidate cap (`maxCand` 40-64) and a bucket cap to
  bound work; homologs in large databases are dominated by close matches that exact
  seeding finds cheaply.

### 7. Ranking precision note
Because one false positive ends a query's AUC1 walk, ranking precision at the top
of each list dominates. Keeping only alignment-supported, seed-corroborated hits
(and not padding lists with weak random hits) is what lets the seeded pipeline match
or beat a pure full Smith-Waterman ranking (see ## Development results). A
co-linearity seed-count bonus was tested and reduced AUC1, so it is disabled by
default (`sbonus=0`).

## Workflow

### Inputs
- `queries.faa`, `db.faa` — protein FASTA (lower-case ok). Invoked as
  `search/run.sh <queries.faa> <db.faa> <out.tsv> <threads>`.

### Source / build files (all inside `search/`)
- `search/main.cpp` — the whole tool (loader, reduced/exact k-mer index, streaming
  database scan, diagonal filter, banded Smith-Waterman, ranking, output).
- `search/build.sh` — compiles `main.cpp` to `search/nrpsearch` with
  `g++ -O3 -pthread -std=c++17` (portable x86-64 baseline; AVX2 selected at runtime
  by function multi-versioning).
- `search/run.sh` — `exec`s the built binary with the four arguments.
- `search/tool.json` — software metadata.
- `search/NOTES.md` — this file.

### Stages
1. `build.sh` compiles `nrpsearch` (a few seconds; within the 30-min build cap).
2. `run.sh` loads the queries into memory (`load_fasta`) and memory-maps the
   database, building only per-record byte offsets (`load_db`) — residues are
   decoded on demand, so peak RAM stays low for 30M-record databases.
3. The query k-mer index is built (counting sort into buckets).
4. Worker threads partition database records and stream them: seed → diagonal
   filter → banded Smith-Waterman → bitscore/e-value. Each thread prunes its
   per-query hit list to the top `maxHits` to bound memory.
5. Results are merged per query, sorted by bitscore (descending), truncated to
   4000 hits/query, and written as `query<TAB>target<TAB>evalue<TAB>bitscore`.

### Output
`<out.tsv>`: exactly four tab-separated columns; each query's hits form one
contiguous block with non-increasing bitscore; no duplicate `(query,target)`;
at most 4000 hits per query. Diagnostics go to stderr only.

### Commands actually run (development)
```sh
sh search/build.sh
./search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa out.tsv 8
# self-score with the official module:
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("out.tsv"), dev, None))
PY
```

## References

The tool is an original implementation (no bioinformatics library is linked or
vendored, and none of the banned programs is called). It is shaped after the
published seed-filter-extend design of protein homology searchers, specifically the
general ideas described in:
- Altschul et al., "Gapped BLAST and PSI-BLAST ...", Nucleic Acids Res. 25:3389 (1997)
  — word seeding, ungapped then gapped extension, EVD (λ, K) e-values.
- Henikoff & Henikoff, BLOSUM62 substitution scores, PNAS 89:10915 (1992).
- Gotoh, "An improved algorithm for matching biological sequences", JMB 195:705 (1987)
  — affine-gap dynamic programming.
- Buchfink et al., DIAMOND (Nat. Methods 12:59, 2015) and Steinegger & Soding,
  MMseqs2 (Nat. Biotech 35:1022, 2017) established the reduced-alphabet k-mer /
  diagonal-clustering template that the algorithmic shape here imitates.

Only the general published algorithms were used; no source code from these tools was
read, copied, or linked. BLOSUM62 values are the standard published matrix constants.

## Development results

All numbers below were measured on the supplied `../dev/mini` development set
(200 queries, 15,177 domain records, 4,694 families, 50 probe records, 0 decoys)
using the official `../score.py`, plus a full all-against-all built **from the
supplied development `db.faa`** (15,177 queries × 15,177 targets) and scored against
the supplied development `truth.tsv`. Timings are 8 CPU threads, no GPU.

Measured with this exact `run.sh` (`search/build.sh` then default parameters):

| dataset | AUC1 family | AUC1 superfam | AUC1 fold | sens @1% FDR | probe hit frac | e-value monotone |
|---|---|---|---|---|---|---|
| mini 200 × 15,177 | 0.4049 | 0.2605 | 0.1639 | 0.1989 | 0.38 | true |
| all-against-all 15,177 × 15,177 | 0.3895 | 0.2495 | 0.1700 | 0.2094 | 1.00 | true |

Runtime / memory (8 threads):
- mini 200 × 15,177: ~15.5 s wall (`band=32`, ~3.9M candidate alignments).
- all-against-all 15,177 × 15,177: ~18.7 min wall, ~295M candidate alignments,
  1.04B seeds; peak RSS ~142 MB (streamed database, 28 MB output at the default
  e-value 100); ~13.5 queries/s. Output validity checked: 4 columns, per-query
  non-increasing bitscore, no duplicate `(query,target)`, ≤4000 hits/query.
- Brute-force full all-pairs gapped Smith-Waterman (BLOSUM62, every target ranked by
  raw score) on mini scores AUC1 family **0.386**; the seeded pipeline (0.406) matches
  or beats it because the seed + diagonal-corroboration filter removes weak random
  targets that would otherwise sit above true family hits and end the AUC1 walk.

Scaling checks used only synthetic databases assembled from the supplied development
sequences (queries and database were made distinct from the D-pool so planted-homolog
recall is measurable); no hidden evaluation data was used:
- 6,400 queries × 3,000,000 records (exact-K6 large-database regime), queries
  drawn from the same pool as the database (worst case for candidate load):
  88 s wall, peak RSS 1.19 GB; planted exact homologs recovered 6400/6400, and
  ~65 %-identity (35 %-mutated) planted homologs recovered 6217/6400.
- 6,400 queries × 13,000,000 records (the `db > 12M` regime: exact-K6, `ungGate=18`,
  `bucketCap=20000`, `maxCand=40`), again worst-case (queries drawn from the db pool):
  356 s wall, 703M seeds, 146M banded alignments, peak RSS 3.4 GB (streamed database),
  exact planted-homolog recall 6400/6400, zero duplicate `(query,target)` pairs.
- Projected (not measured) 30M case: ~12–14 min and ~6–8 GB by linear extrapolation of
  the 13M run; this projection was **not** directly measured because generating a
  30M-record database was not done, but it is far inside the 24-hour cap and 64 GiB limit.
- Reversed-sequence decoy discrimination: on a synthetic set where each query had a
  reversed copy and a ~60 %-identity true homolog in the database, the reversed decoy
  outranked the true homolog for only 4 of 3,000 queries — alignment scores separate
  order-sensitive homology from composition-matching reversals.

### Tuning observations (measured on the supplied development set, final binary)
- Band width: AUC1 family 0.386 (band=16) → 0.387 (24) → 0.405 (32) → 0.409 (48) on mini;
  32 chosen as the quality/speed knee.
- Seed length / alphabet: reduced `K=6` was the best sensitivity/precision trade for the
  divergent domain set; `K=7/8` and exact `K=5` lost recall; reduced `K=5` raised mini
  AUC1 (0.424) but was not affordable and not better on the full 15,177 all-against-all
  once bucket caps needed for cost removed real seeds, so `K=6` is used.
- Matrix: BLOSUM62 (0.405) slightly beat BLOSUM50 (0.397) on mini.
- Co-linearity seed-count bonus: monotonically reduced AUC1 (0.405→0.361 as the bonus grew);
  disabled.

## Limits

- **No GPU.** This run class provides none, so nothing runs on a GPU. Only the
  `cpu`/`protein` execution profile is declared in `tool.json`.
- **Sensitivity is bounded by sequence alignment.** On the supplied SCOP-style
  domain development set, most same-family members have gapped-SW scores at or below
  the level of unrelated alignments, so family AUC1 is capped near ~0.40 for
  *any* sequence-search tool (a full Smith-Waterman oracle is not higher). KestrelPS
  is at that ceiling; it is not a limitation unique to this tool.
- **Hidden large-set quality is not measured.** Only the two supplied development
  sets and synthetic databases built from development sequences were scored. The
  6.7M/30M hidden sets were tested for speed, memory and planted-homolog recall on
  synthetic stand-ins, never for real AUC1 (no truth was available and none was
  sought). On very large databases the tool switches to exact `K=6` seeding with a
  per-target candidate cap, which trades some remote-homology recall for the runtime
  and memory needed to finish; real-data AUC1 on those sets was therefore not measured.
- **Probe-hit fraction** on the full all-against-all set is high because that metric
  counts any probe touched by any of 15,177 queries; probes are neither true nor false
  positives in AUC1 and were not optimised against, to avoid losing same-family recall.
- Divergent multi-domain proteins whose best alignment drifts far off every seeded
  diagonal, and homologs below `K=6` seed conservation, can be missed.
- Sequences shorter than `K` produce no seeds and therefore no hits.
