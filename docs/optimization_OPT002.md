# OPT-002: compare three non-genotyped block solvers

After this study, randPedGenPCA 0.0.0.9003 adopted the reduced solver as one
production default for all sizes. See [the production guide](production_solver.md).
The comparison below records the explicitly selected study strategies and their
original source versions; its measurements have not been relabelled.

Implemented and measured on the Mac on 5 November 2026. The study used cached
Cholesky as its reference and selected all strategies explicitly. The subsequent
production policy uses one reduced-plus-cached-Cholesky route for all sizes.
Production code forms no explicit inverse.

## Inputs and hardware

The two saved datasets have one fixed pedigree of **20,000 individuals**, with
**500 or 4,000 genotyped individuals**, 1,000 markers and nested genotypes.
The Mac has **24 GiB physical RAM**. Available memory varies with other apps;
physical capacity is not a guaranteed job budget. Each measurement uses a fresh
R process and one computational thread. PCA settings are H, rho=5, q=4, l=20,
epsilon=0.01, marker centering="0.5", 50 trace vectors and seed=123.

## Strategies

### Cached Cholesky

This is OPT-001's direct reference. For Li = inverse(L), A = L L', define
B = inverse(A) = Li' Li. Construct the sparse non-genotyped block B11 once,
factor it once, and reuse that factor for every changing RHS. B11 is not the
block A11 and its inverse is not obtained by simply subsetting A.

### Matrix-free PCG

PCG applies B11 to a block V as

```text
B11 V = Li_non_genotyped' (Li_non_genotyped V)
```

It neither constructs B11 nor factors it. The Jacobi preconditioner consists of
the inverse column-squared norms of Li_non_genotyped, stored as a vector. RHS
columns are solved independently with an R implementation of PCG. A relative
**true residual** at most 1e-10 is required, with a maximum of 1,000 iterations
per RHS. Zero RHS columns need zero iterations. Curvature checks and true
residual recomputation detect breakdown and recursive-residual drift. Failure
raises a condition containing diagnostics; there is no hidden direct fallback.

This is approximate linear algebra. Inner residual tolerance alone does not
guarantee PCA accuracy, symmetry or unchanged eigenvectors. Returned eigenvalues,
aligned scores, subspaces, trace and variance proportions are checked separately
against cached Cholesky. Results describe this implementation/preconditioner and
tolerance, not all possible PCG implementations.

### Exact dependency reduction from the pedigree factor

Start with genotyped individuals and retain every nonzero row dependency in Li
recursively. For ordinary pedigree inverse factors these are parental/ancestral
dependencies. The closure also handles correlated founder-factor dependencies
and cycles; it does not arbitrarily delete rows from B11.

After permuting retained individuals K before dropped individuals D, closure
ensures Li[K,D] = 0. The factor has block form

```text
Li = [ L_KK     0   ]
     [ L_DK   L_DD  ]
```

Marginalizing the dropped innovations leaves precision L_KK' L_KK for the
retained variables, preserving the original A[genotyped,genotyped]. The Masuda
product is then computed with Li[K,K] and its smaller non-genotyped block.
The same full-pedigree getHx outer products are retained: final PCA scores still
have **20,000 rows**, not just the retained count. Original factor values,
including inbreeding information, are preserved; the pedigree is not resimulated.

The retained counts are 12,171 (500 genotyped) and 16,954 (4,000 genotyped),
reducing internal systems from 19,500 to 11,671 and from 16,000 to 12,954.

## Incremental versions

| Component/stage | Commit | Version |
|---|---|---|
| OPT-001 pedigreeTools reference | `2977ee9` | 0.2.0.9001 |
| OPT-001 randPedGenPCA reference | `b12eb49` | 0.0.0.9001 |
| Initial three-strategy implementation | `26b260d` | pedigreeTools 0.2.0.9002 |
| Selectable PCA/Hutch++ solvers | `a69bf3c` | randPedGenPCA 0.0.0.9002 |
| Indexed ancestor traversal | `4820a1e` | pedigreeTools 0.2.0.9003 |

The initial reduction implementation spent substantial time in named-list
searches and repeatedly extending its queue. A separate commit uses indexed
adjacency and a preallocated queue. The retained IDs were checked **identical**
on both actual datasets. One diagnostic measurement reduced closure time from
1.417 to 0.036 s and from 2.333 to 0.036 s; these are component checks, not
whole-PCA speedups. The full three-strategy comparison is repeated after this
change. Initial results are preserved and labelled prototype, not overwritten.

The final cached fits were also compared with the original saved profvis fits:
all selected fields agreed within 1e-8. The queue-only change produced identical
eigenvalues, eigenvectors, scores, sdev and variance proportions before/after
on both real cases. These checks distinguish numerical equivalence from exact
identity; timing and solver-diagnostic fields are intentionally excluded.

All commits are local on `optimization/opt002-masuda-solvers`. Full IDs, hashes,
patches, component checks, test records and measurements are recorded in
`reports/optimization/OPT002/` and `archive/optimization_OPT002_20261105/`.

## Measured results

See `reports/optimization/OPT002/results.md` and `comparison.html` for the final
three-repeat table, precision and component review. The final reduced strategy
was fastest and had the lowest median peak RSS in both saved cases. PCG was
slower; its median peak RSS was lower at 500 genotyped and higher at 4,000.

## Compare and inspect results

The comparison creates independent processes, rotates strategy order, records
every repetition and checks all fits before reporting a speedup. Its primary
times exclude loading inputs and saving reports; process wall time and peak RSS
are recorded separately. Peak RSS uses macOS bytes or Linux KiB, normalized to
MiB. Factor object size is a separate diagnostic and must not replace peak RSS.

Reproduce with a new output folder from the Mac terminal:

```sh
cd ~/Documents/GitHub/randPedGenPCA-benchmarks

Rscript validation/compare_masuda_solvers.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  ../RandPedGenPCA/randPedGenPCA output/OPT002_repeat_g500 3 1e-10 1000 FALSE

Rscript validation/compare_masuda_solvers.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  ../RandPedGenPCA/randPedGenPCA output/OPT002_repeat_g4000 3 1e-10 1000 FALSE
```

Arguments after the output are repetitions, PCG tolerance, maximum iterations,
and H centering. This runs real PCA computation; the script never substitutes
a failed solver. Failed/inaccurate runs stay in comparison.csv but receive no
reported speedup. Accuracy thresholds are 1e-6 for eigenvalue, aligned-score,
trace and variance-proportion relative errors and subspace distance. The test
suite also compares methods to tiny dense reference calculations with tighter
tolerances. No dense reference matrix is built for the 20,000-animal runs.

For every run inspect `measurement.csv`, `solver_diagnostics.rds`,
`solver_history.csv`, `fit.rds`, session information and dependency function
snapshots. Aggregate files are `measurements.csv`, `accuracy.csv`,
`comparison.csv` and `summary.csv`. The coordinator snapshots its worker,
checks unchanged input/module hashes, and rejects a dependency change mid-study.

The shareable table report is generated from these files, separately from the
native profvis visualizations:

```sh
Rscript validation/render_solver_report.R \
  reports/optimization/OPT002/comparison.html \
  output/OPT002_final_n20000_g500_20261105 \
  output/OPT002_final_n20000_g4000_20261105

open reports/optimization/OPT002/comparison.html
```

## Use a strategy in R

Restart RStudio's R session after updating installed packages. Versions for this
comparison are pedigreeTools 0.2.0.9003 and randPedGenPCA 0.0.0.9002. Calling the
following function runs a PCA, not just report rendering:

```r
set.seed(123)
fit <- randPedGenPCA::rhpca(
  ped, M, rho = 5, q = 4, l = 20, numVectorsTrace = 50,
  solver = "pcg", solver_tol = 1e-10, solver_maxiter = 1000,
  solver_preconditioner = "jacobi"
)
attr(fit, "diagnostics")$solver
```

Use `solver="cholesky"` or `solver="reduced"` for direct alternatives. PCG
controls do not change the direct-solver mathematical operation. Keep all other
settings fixed when comparing solvers. Cholesky was the default in the measured study version; the subsequent
production default is reduction with cached Cholesky for every input size.

## Native profvis and component review

The profiler accepts optional SOLVER, TOL and MAXITER after the original inputs:

```sh
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript validation/profile_profvis.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  ../RandPedGenPCA/randPedGenPCA output/profvis_solver_repeat_g500 \
  FALSE 4 20 50 123 reduced 1e-10 1000
```

The source snapshots now include the new solver functions and getGx. Native
HTML/RDS profiles embed the measured source; raw rebuilds verify stored source
hashes and remap paths to those snapshots. A profile is not reused as an
unprofiled runtime measurement.

`oraculumLi()` was checked against an explicit A product only on a tiny test.
Its implementation is correct: solve Li' and then Li to obtain A X. A misleading
A-inverse comment was corrected. The coefficient factor remains sparse;
dense intermediate/result blocks of size n by number-of-vectors are expected.

`getGx()` is already matrix-free with respect to G: it accumulates
Z_block (Z_block' X) and a ridge contribution, using dense genotype/RHS blocks.
It does not create a dense pedigree precision matrix. Block validation and
centering are repeated on calls; caching centered blocks is a possible later
tradeoff between time and memory, not included in this solver comparison.
Actual inclusive sampled component times are recorded after profiling the
final direct strategies. Inclusive times overlap and cannot be added together.

## References

- PCG method and SPD requirements: https://netlib.org/linalg/html_templates/node20.html
- Matrix factorization options: https://stat.ethz.ch/R-manual/R-devel/library/Matrix/html/Cholesky-methods.html
