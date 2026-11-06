# OPT-001: reuse the non-genotyped A-inverse block factorization

This records the OPT-001 reference state. Current solver extensions and installed
versions are documented in [OPT-002](optimization_OPT002.md). The version examples
below describe OPT-001, not the newest installed dependency.

The separate [target-size comparison protocol](factorization_target_comparison.md)
uses frozen OPT-001 versions to measure the original-versus-cached change without
dependency reduction on the saved 20,000-animal cases. Its results are stored in
`reports/optimization/OPT001_target_20261106/`; the small validation below remains
an unchanged historical record.

Implemented on 5 November 2026. This changes repeated factorization work, not
the Schur-complement formula, PCA parameters or score scaling.

## Versions

| Component | Frozen reference | Candidate |
|---|---|---|
| pedigreeTools | `3d8914d` (0.2) | `2977ee9` (0.2.0.9001) |
| randPedGenPCA | `f1b8a45` (0.0.0.9000) | `b12eb49` (0.0.0.9001) |

The benchmark profiler migration is recorded separately in commit `173b9b2`.
The optimization record and measurement scripts are tracked by the benchmark
commit containing this document. All changes are local on branch
`optimization/opt001-cached-factorization`; no push is performed by this work.
Full commit IDs and candidate source hashes are in
`reports/optimization/OPT001/change_record.json`. Original source snapshots
are in `archive/optimization_20261105/reference/`; commit patches are in the
same archive's `patches/` directory. Existing 20,000-animal fits/profiles are
retained without modification.

## Mathematical meaning

Let B = inverse(A), with block 1 non-genotyped and block 2 genotyped. The old
local name `A11` meant **B11**, not the corresponding block of A. With
Li = inverse(L), A = L L', we have B = Li' Li and

```r
Li_non_genotyped <- Li[, non_genotyped, drop = FALSE]
Ainv11 <- Matrix::crossprod(Li_non_genotyped)
```

The product remains

```text
inverse(A22) x = B22 x - B21 solve(B11, B12 x)
```

Replacing the solve by `B11 %*% v` would be wrong. The inverse of a principal
block is generally not the corresponding block of the inverse.

## Implementation and cache lifetime

1. `pedigreeTools::prepareMasuda(Li, genotyped)` builds and factors Ainv11 once.
   Sparse inputs retain the sparse coefficient block. On the tested Matrix
   1.7.1, the cached sparse factorization uses the same permuted simplicial
   LDL' settings as the former sparse `solve` method, including LU fallback.
2. `implicitMasuda(..., masuda=cache)` solves for changing right-hand sides
   using that factor. It does not rebuild Ainv11. The resulting block vectors
   remain dense, as in the original code.
3. `getHx(..., masuda=cache)` reuses the cache for its two Masuda products and
   later calls. Existing callers without a cache still work; one cache is
   prepared for that getHx call. Standalone implicitMasuda calls remain valid.
4. `makeHxOperator()` prepares one cache tied to the fixed Li and genotyped IDs.
   `rhpca.default()` shares that closure between the extracted internal Hutch++
   helper and `randHxSVD()`. Pedigree dispatch delegates after computing Li once.
   Standalone `hutchH()` and standalone `randHxSVD()` prepare their own context.

The cache stores its Li and genotype-ID order and rejects reuse with different
values or ID order. It is scoped to an operator, not global. All-genotyped
pedigrees use no non-genotyped factorization. A new genotype subset must have a
new context. Gaussian and Rademacher draw order is preserved. This first change
does not attempt a broad rewrite of conversions, genomic products or metafounder
estimation routines.

## Validation already performed

- Existing pedigreeTools test suite plus new cache tests passed. The new tests
  compare against dense inverse(A22) products only on a six-animal example,
  cover sparse/dense factors, multiple/single RHS columns, reordered IDs,
  invalid-cache rejection and the all-genotyped case.
- Instrumented tests verify one sparse factorization across repeated cached
  getHx calls and one preparation for an entire PCA including Hutch++.
- Existing randPedGenPCA numerical, Hutch++, centering, rank and oversampling
  tests passed, both on working source and the installed candidate package.
- Separate-process reference/candidate comparisons used a saved 1,200-animal
  pedigree, 200 genotyped, 100 markers, seed 123, rho=5, q=4, l=20 and 50 trace
  vectors, with one computational thread. H used three repeats; CHC used two.
  Eigenvalues, eigenvectors, U*d scores, sdev and variance proportions had zero
  maximum absolute difference in these runs (all.equal tolerance 1e-8).

The small input RDS is preserved in
`archive/optimization_20261105/small_input.rds`. Measurement/correctness CSVs
are copied into `reports/optimization/OPT001/`. Full run outputs remain under
`output/optimization_OPT001_small_verified_20261105/` and
`output/optimization_OPT001_small_centered_20261105/`.

| Small validation | Repeats | Reference median PCA | Candidate median PCA | Reference median peak RSS | Candidate median peak RSS |
|---|---:|---:|---:|---:|---:|
| H | 3 | 0.085 s | 0.060 s | 291.0 MiB | 282.7 MiB |
| CHC | 2 | 0.089 s | 0.065 s | 288.4 MiB | 303.4 MiB |

These short runs validate the comparison workflow, not target-size performance.
RSS varies and increased in the centered example; no general memory reduction
is claimed. Cached factors remain resident during the operator lifetime. Time
and peak RSS must be measured on the two real saved datasets before a target-size
speedup is reported. Profiled time is not an unprofiled timing benchmark.

## Run the real before/after comparison

From the Mac terminal at the benchmark repository root:

```sh
Rscript validation/run_factorization_comparison.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  output/OPT001_compare_g500 3 FALSE

Rscript validation/run_factorization_comparison.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  output/OPT001_compare_g4000 3 FALSE
```

This is real computation: three original and three candidate PCAs per command.
The script retrieves the exact frozen reference from local Git, snapshots the
current candidate, and installs each dependency in an isolated temporary library.
It does not replace the user's normal library. It alternates measurement order,
records each fit, source hashes, dependency bodies, session, runtime and peak RSS,
and checks numerical results before exporting medians and speedups.
`/usr/bin/time` measures RSS (bytes on macOS, KiB on Linux). If a sandbox blocks
its system queries, run from the ordinary Mac terminal.

Inspect `summary.csv`, `correctness.csv`, and the complete `measurements.csv`.
A new output folder is required for each attempt. An error is not a successful
measurement; preserve its logs rather than overwriting a previous result.

## Profile the candidate afterwards

The updated packages are installed in the normal Mac R library with source
references retained. Restart any RStudio R session that had the old package
loaded. Check versions:

```r
packageVersion("pedigreeTools")  # 0.2.0.9001
packageVersion("randPedGenPCA") # 0.0.0.9001
```

Use the same saved data and numerical settings, with a new output directory:

```sh
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript validation/profile_profvis.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  ../RandPedGenPCA/randPedGenPCA \
  output/profvis_OPT001_20261105/g500 FALSE 4 20 50 123

open output/profvis_OPT001_20261105/g500/profile.html
```

Repeat with `data_g4000.rds` and a new `g4000` output directory. In the native
report, inspect preparation as well as repeated solves. The intended change is
one factorization per PCA rather than repeated factorization; it does not remove
the first factorization or the changing right-hand-side solves.

Old native HTML/RDS reports embed original source code. Raw profiles contain
source paths that can become stale after edits. The viewer's raw-file fallback
now verifies and uses saved source snapshots before parsing, protecting the
association between line times and the source actually measured.
