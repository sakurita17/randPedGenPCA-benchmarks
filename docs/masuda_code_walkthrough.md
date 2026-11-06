# Masuda: two code changes, one genotyped inverse product

This is a reading guide, not a replacement implementation. Short snippets omit
validation, convergence diagnostics and the LU fallback. The production function
is in pedigreeTools/R/utils.R; dependency traversal and the solve helper are in
pedigreeTools/R/masuda-solvers.R. No numerical code is changed by this guide.

## The operation that stays the same

With B = inverse(A) = Li' Li, g genotyped and u non-genotyped:

```text
Y = inverse(A[g,g]) X
  = B[g,g] X - B[g,u] solve(B[u,u], B[u,g] X).
```

X has one row per genotyped animal. Y has the same row count. This Masuda
product is used inside the full H operator; H products and PCA have one row per
animal in the original pedigree. Do not confuse these two output dimensions.

## Original: preparation inside every Masuda call

The original function creates the coefficient block and calls solve for each
new input. The original local variable A11 is named AInv11 here to clarify that
it is a precision block, not a block of A. This is the costly middle section:

```r
Li_u <- Li[, non_genotyped, drop = FALSE]
AInv11 <- Matrix::crossprod(Li_u)
w <- as.matrix(Matrix::solve(AInv11, v))
```

In Matrix 1.7.1 the dsCMatrix/matrix solve method first requests a sparse
Cholesky factorization (with LU fallback) and then solves using that factor.
The block has been rebuilt, so this code does not explicitly reuse its
factorization across Masuda calls.

Frozen reference: pedigreeTools 3d8914d; randPedGenPCA f1b8a45.

## Change 1: prepare once, then reuse

Preparation moves outside the repeated products. Full-system preparation has
this mathematical core:

```r
Li_u <- Li[, non_genotyped, drop = FALSE]
AInv11 <- Matrix::crossprod(Li_u)
factor <- Matrix::Cholesky(
  AInv11, perm = TRUE, LDL = TRUE, super = FALSE
)
```

The middle section of each subsequent Masuda product becomes:

```r
w <- as.matrix(Matrix::solve(factor, v))
```

The matrix, genotype set and ordering stay fixed, while v changes with the
probe block. The cached factor must be rebuilt if its defining input changes.
In production the prepared context is shared by Hutch++ and randomized PCA.

Current API illustration, assuming Xg1 and Xg2 are genotype-row probe blocks:

```r
cache <- pedigreeTools::prepareMasuda(Li, genotyped, method = "cholesky")
Y1 <- pedigreeTools:::implicitMasuda(Xg1, Li, genotyped, masuda = cache)
Y2 <- pedigreeTools:::implicitMasuda(Xg2, Li, genotyped, masuda = cache)
```

`implicitMasuda` is an internal package function; `:::` is used only to expose
the low-level operation in this explanation. Ordinary PCA calls prepare their
own shared context. Preparing a new cache inside every repeated call would
discard the cross-call reuse benefit.

Frozen first cache-only version: pedigreeTools 2977ee9; randPedGenPCA b12eb49.

## Change 2: reduce the auxiliary factor before the same preparation

The additional lines in the preparation choose the working factor:

```r
keep <- masuda_dependency_closure(Li, genotyped)
work_Li <- Li[keep, keep, drop = FALSE]
work_non_genotyped <- setdiff(rownames(work_Li), genotyped)

Li_u <- work_Li[, work_non_genotyped, drop = FALSE]
AInv11 <- Matrix::crossprod(Li_u)
factor <- Matrix::Cholesky(
  AInv11, perm = TRUE, LDL = TRUE, super = FALSE
)
```

Dependency closure starts with the genotyped rows, adds all nonzero column
dependencies of every retained row, and repeats until no new IDs are found.
It preserves original order and does not truncate generations or small entries.
For the ordinary pedigree factor these dependencies are parents/ancestors.

If K is retained and D dropped, the required condition is Li[K,D]=0. With
P=Li[K,K], P' P = inverse(A[K,K]); thus the genotyped covariance block and its
inverse products are unchanged. This is not arbitrary deletion of rows/columns
from the original B=Li' Li. See reduction_equivalence.md for the proof.

The API differs by one preparation argument:

```r
cache <- pedigreeTools::prepareMasuda(Li, genotyped, method = "reduced")
Y1 <- pedigreeTools:::implicitMasuda(Xg1, Li, genotyped, masuda = cache)
Y2 <- pedigreeTools:::implicitMasuda(Xg2, Li, genotyped, masuda = cache)
```

The original Li is still passed to bind/validate the cache. Inside Masuda,
the local working factor is the retained one. getHx continues to apply the
original full Li for A products and returns all original pedigree rows.

## Shared Masuda body: read the six operations

The following simplified body shows the current two direct routes. The actual
implementation additionally validates the cache, supports missing-cache calls,
and records diagnostics through solve_masuda(). Here the cache must be prepared.

```r
implicitMasuda_explained <- function(X, cache) {
  # 1. Use the full or reduced working factor, chosen during preparation.
  Li <- cache$work_Li
  g <- cache$genotyped
  u <- cache$work_non_genotyped

  # 2. Embed genotype inputs; multiply by the working precision matrix.
  V <- matrix(0, nrow(Li), ncol(X),
              dimnames = list(rownames(Li), colnames(X)))
  V[g, ] <- X
  full <- Matrix::crossprod(Li, Li %*% V)

  # 3. Extract the direct genotyped term and the internal right-hand side.
  y <- full[g, , drop = FALSE]
  if (!length(u)) return(y)
  v <- full[u, , drop = FALSE]

  # 4. Reuse the saved factor; do not rebuild or refactor the block.
  w <- as.matrix(Matrix::solve(cache$factor, v))

  # 5. Apply the correction induced by the non-genotyped solve.
  V[,] <- 0
  V[u, ] <- w
  correction <- Matrix::crossprod(Li, Li %*% V)

  # 6. Return inverse(Agg) X, in the original genotype order.
  y - correction[g, , drop = FALSE]
}
```

This educational body is restricted to prepared direct-solver contexts; it is
not a PCG implementation. It is not installed or used for benchmark measurements.
The production function calls solve_masuda(cache,v) at step 4.

## What changes in the measured 500-genotyped example?

| Property | Original | Cached full | Cached reduced |
|---|---:|---:|---:|
| Full pedigree and PCA rows | 20,000 | 20,000 | 20,000 |
| Masuda working-factor rows | 20,000 | 20,000 | 12,171 |
| Internal solve dimension | 19,500 | 19,500 | 11,671 |
| Block construction/factorization | Repeated | Once per shared operator | Once per shared operator |
| Masuda output rows | 500 | 500 | 500 |

The cache-only matched experiment measured 113.420 versus 7.827 seconds (three
runs per version, medians). The separate OPT-002 experiment measured cached full
versus cached reduced at 7.752 versus 2.982 seconds. These are distinct experiments,
versions and measurement dates, not three timings from one matched run.

Sources: frozen snapshots in archive/optimization_20261105/reference and
archive/optimization_OPT002_20261105/reference; current scientific commits
pedigreeTools 4820a1e and randPedGenPCA a85ab85. Direct operator verification,
accuracy tests and measured comparisons are recorded separately in reports/.
