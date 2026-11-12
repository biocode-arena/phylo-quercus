# Quercus 0.1.0 — maximum-likelihood phylogenetic tree builder

CPU-only, OpenMP, written from scratch in C++17 (no external libraries, no GPU).
`run.sh <msa.fasta> <out.nwk> <threads>` writes an unrooted, fully resolved
Newick tree (trifurcation at the top-level node) with branch lengths and every
input sequence name.

## Pipeline

1. **Input / alphabet.** FASTA is read in one pass; the sequence name is the
   first whitespace-delimited token of the header. The alphabet is detected by
   the fraction of `ACGTUN` among letters (>92% → DNA, else amino acid).
   Ambiguity codes and gaps are treated as missing data (a flat conditional
   vector), which is the usual ML treatment of gaps as unknown states.

2. **Model.**
   * DNA: **GTR+F+Γ4**. Equilibrium frequencies are empirical; the five free
     exchangeabilities (G↔T fixed to 1) are optimised by coordinate-wise
     multiplicative line search on the full tree likelihood.
   * Protein: **LG+F+Γ4** — the Le & Gascuel (2008) exchangeability matrix
     (embedded in `src/model.h`) with empirical equilibrium frequencies.
   * Rate heterogeneity: 4-category **discrete Γ**, equal weights, category
     means computed from the incomplete-Γ function (Yang's formulation,
     implemented in `src/model.h`); the shape α is chosen from a 7-point grid
     {0.2 … 2.5} by full-tree likelihood.
   * `Q = R·diag(π)` is symmetrised by `diag(√π)` and diagonalised with a
     Jacobi rotation sweep, so `P(t)` is an exact matrix exponential.

3. **Starting tree: neighbour joining** on corrected pairwise distances.
   Distances use a stride subsample of columns bounded so that the all-pairs
   scan stays near 2·10¹¹ byte comparisons (≥400 columns, all columns for
   ≤ ~1000 taxa); Jukes-Cantor correction for DNA, Kimura's protein correction
   for amino acids, both capped at 5 substitutions/site. NJ is the textbook
   O(n³) algorithm on a float32 matrix with slot compaction (the active set
   stays contiguous, so the Q-criterion minimum search is a cache-friendly,
   OpenMP-parallel, vectorisable scan). The resulting tree is re-rooted at its
   centroid node to keep traversal depth (and hence scratch memory) small, and
   is written to the output file immediately, so a valid tree exists from the
   first seconds of the run.

4. **Likelihood kernel.** Site patterns are compressed (identical columns
   merged, integer weights). Felsenstein pruning with per-pattern/per-category
   conditional vectors in float32, accumulated in double across the children of
   a node, and rescaled to maximum 1 whenever the maximum drops below 1e-9
   (the log of each rescaling is carried in a per-node, per-pattern double).
   This two-sided discipline was necessary: with a fixed-factor rescale, the
   three-way combine at the top node underflowed float32 and silently produced
   garbage likelihoods.
   Parallelism is **site-parallel**: every conditional-vector and likelihood
   reduction is an OpenMP loop over patterns, enabled only above a work
   threshold so small alignments do not pay barrier overhead.

5. **Branch lengths.** For a branch with conditional vectors `x`, `y` the
   per-site likelihood is written in the eigenbasis as
   `Σ_k a_k b_k exp(λ_k r_c t)` with `a = Vᵀ(√π·x)`, `b = Vᵀ(√π·y)`.
   The coefficients cost two matrix-vector products, after which each trial
   length costs only `patterns × categories × states` operations, so Brent's
   method on `t ∈ [1e-6, 8]` is cheap. Every branch is optimised in each
   traversal.

6. **Topology search.**
   * **NNI hill climbing.** A pre-order traversal keeps the "outside" vector
     (`dn`) on a depth-indexed stack while the "inside" vectors (`up`) are
     stored for all internal nodes. At each internal edge the three quartet
     arrangements of the four surrounding subtrees are evaluated with the
     central branch re-optimised, and the best is applied in place. Each round
     ends with a full recomputation and an exact likelihood: if the round made
     the tree worse (the within-round vectors go slightly stale as moves are
     applied), the round is rolled back from a snapshot. Rounds repeat until
     no move is accepted.
   * **SPR.** `dn` is then also stored for every internal node. For each
     subtree in turn, the tree is conceptually pruned and the subtree is
     re-scored at every edge within `maxrad` edges of the pruning point
     (5 edges, 3 for ≥3000 taxa). The vectors on the far side of each
     candidate edge come straight from the stored `up`/`dn` arrays — walking
     outward from the pruning point guarantees they never contain the pruned
     subtree — while the near-side vector is rebuilt incrementally along the
     search path (one scratch vector per live search-stack entry). Each score
     is therefore an *exact* likelihood of the rearranged tree, with the target
     edge split in half and the pendant branch optimised. Improving moves are
     collected, sorted by likelihood and applied greedily subject to a
     node-disjointness test; the round is verified exactly and rolled back if
     it did not help. SPR and NNI alternate until neither gains.
   * **Stochastic perturbation.** A short tail phase applies `n/50` random
     NNIs and re-optimises, keeping the better tree; it stops after 6
     consecutive failures, and in practice gains almost nothing, so it is
     bounded to a small multiple of the time already spent rather than being
     allowed to consume the whole cap.

7. **Resource limits.** Conditional-vector memory is capped (default 11 GB,
   `QUERCUS_MEM`); the pattern count is chosen from that cap given
   `2·(n−2) + depth` vectors of `patterns × 4 categories × states` floats, and
   columns are stride-subsampled to fit. All columns are used for the sizes
   where that fits (every dataset tested here). The wall-clock budget defaults
   to 1.55 h for <4000 taxa and 10.2 h above that (`QUERCUS_MAXSEC`), leaving
   margin under the benchmark caps; the search checks the deadline inside every
   traversal, and the current best tree is rewritten after every improvement,
   so an interrupted run still leaves a complete tree.

## What runs where

No GPU is used (none was allocated for this run). The hot loops are the
conditional-vector combines and the pattern reductions; both are OpenMP
loops over site patterns, so all 8 threads work on the same traversal step.

## Files

* `run.sh` — entry point (rebuilds via `build.sh` if `bin/quercus` is absent).
* `build.sh` — compiles `src/quercus.cpp`; tries `-march=native`, then
  `-march=x86-64-v3`, then `-msse4.2`, then plain, keeping the first binary
  that actually executes on the machine (so a build host with wider ISA
  support than the run host cannot produce an illegal-instruction failure).
* `src/quercus.cpp` — everything above.
* `src/model.h` — discrete Γ, incomplete Γ, Jacobi eigensolver, LG matrix.

## Commands run during development

```sh
sh treebuild/build.sh
./treebuild/run.sh ../dev/mini/msa.fasta out_mini.nwk 8

# self-made test data (own simulator, numpy; random topology, GTR/LG+Γ4)
python3 -I sim.py 300  600  dna sim/d300  1 1.0 0.0
python3 -I sim.py 1200 1000 dna sim/d1200 7 1.0 0.1
python3 -I sim.py 600  400  aa  sim/a600  3 1.2 0.15
./treebuild/run.sh sim/d300.fasta  out_d300.nwk  8
./treebuild/run.sh sim/d1200.fasta out_d1200.nwk 8
./treebuild/run.sh sim/a600.fasta  out_a600.nwk  8
python3 -I rf.py <true.nwk> <est.nwk>          # own normalised-RF scorer

# debugging aids (environment variables, all off by default)
QUERCUS_CHECK=1   ./treebuild/run.sh ...   # root vs per-branch likelihood identity
QUERCUS_DEBUG=1   ./treebuild/run.sh ...   # validate structure + exact logL per NNI
QUERCUS_VERBOSE=2 ./treebuild/run.sh ...   # per-round tracing
```

Measured on this development machine (8 threads, znver3):

| data | taxa | cols | start NJ nRF | final nRF | wall |
|---|---|---|---|---|---|
| `dev/mini` (DNA) | 60 | 800 | 0.281 | 0.088 | 8 s |
| own sim (DNA) | 300 | 600 | 0.280 | 0.047 | 24 s |
| own sim (AA, 15% gaps) | 600 | 400 | — | 0.047 | 117 s (1 thread) |
| own sim (DNA, 10% gaps) | 1200 | 1000 | — | 0.044 | ~4 min (NNI converged at 43 s; one SPR pass 60 s) |

The SPR pass found no improving regraft on either converged NNI tree in these
tests, i.e. the NNI optimum was already an SPR optimum within the search
radius; it is kept because it costs little and is the move class that can
rescue a badly placed subtree on harder data.

## References consulted

* Felsenstein (1981) pruning algorithm; Yang (1994) discrete-Γ rate categories.
* Le & Gascuel (2008) "An improved general amino acid replacement matrix"
  — the LG exchangeabilities, taken in PAML format (`lg.dat` numbers only,
  no code) from a public copy of that published table.
* Saitou & Nei (1987) neighbour joining; Studier & Keppler O(n³) formulation.
* General shape of fast ML search (distance start → NNI/SPR hill climbing with
  branch-length optimisation) as described in the FastTree and RAxML papers.
  No code from any phylogenetics program was read, linked, vendored or copied;
  everything here is an independent implementation.
