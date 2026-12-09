# randPedGenPCA

`rhpca()` approximates leading eigenpairs of a hybrid relationship operator
without constructing the full dense matrix. `pedigreeTools::getHx()` supplies
all relationship products; its mathematical construction is unchanged.

```r
pc <- rhpca(ped, M, rho = 5, q = 2, l = 15,
            centredH = FALSE, centred = "0.5", numVectorsTrace = 50)
pc_centered <- rhpca(ped, M, rho = 5, q = 2, l = 15,
                     centredH = TRUE, centred = "observed", numVectorsTrace = 50)
attr(pc, "diagnostics")
```

`centredH = FALSE` selects K = H; `TRUE` selects K = CHC, where
C = I - 11'/n. Products use `centerCols(getHx(centerCols(V)))`, without
forming C. The independent argument `centred` selects genotype centring:
`"0.5"`, `"observed"`, or `"alleleFreq"` with supplied frequencies.

A Gaussian sketch is multiplied by K, with q orthonormalised power iterations.
Pivoted QR removes numerically dependent columns. The full surviving sketch
is used in B = Q'KQ before selecting rho eigenpairs. An incompatible rho
raises an error rather than silently changing output dimensions. Centred
operators have rank at most n-1. QR uses relative threshold
`100 * .Machine$double.eps * max(dim(sketch))` against the largest pivot.

The relative Frobenius asymmetry `norm(B-t(B), "F") / max(norm(B, "F"), eps)`
is checked before symmetrising B and calling `svd(B)`.
The default `symmetryTol = 1e-8` is a diagnostic threshold, not a universal
error guarantee. Investigate factorisations, conditioning, IDs and operator
construction before relaxing it. Diagnostics add no operator calls.

A Cholesky check of B plus a diagonal numerical tolerance rejects materially
indefinite reduced matrices, so SVD cannot silently hide negative eigenvalues.
The tolerance is `100 * eps * nrow(B) * max(singular_values, eps)`.
`d` contains non-negative singular values, equal to eigenvalues for PSD B.
A valid reduced matrix does not certify positive semidefiniteness in directions
outside the sketch.

| Output | Meaning |
|---|---|
| `u` | n by rho approximate orthonormal eigenvectors of K |
| `d` | rho non-negative singular values (eigenvalues for PSD K), descending |
| `x` | n by rho eigenvalue-scaled scores, `sweep(u, 2, d, "*")` |
| `sdev` | `sqrt(d / max(1, n-1))` |
| `rotation` | r by rho right singular vectors of B; r is the surviving sketch rank |
| `center`, `scale` | Selected relationship centring and FALSE, respectively |
| `varProps` | Optional eigenvalues / Hutch++ trace of the same K |

Scores use the original U*Lambda convention, consistent with `rppca`.
`tcrossprod(x)` approximates the dominant low-rank part of K squared.
`sdev` and `varProps` retain their relationship-eigenvalue definitions;
`sdev` is not the empirical standard deviation of these scaled scores.
Plot axes and distances reflect eigenvalue scaling. For scientific validation,
compare with `eigen(K, symmetric = TRUE)` using eigenspace projectors or
score products, which are invariant to signs and rotations within repeated
eigenspaces.

`hutchH()` uses the same operator settings, independent Rademacher sketches,
QR projection and Hutchinson residual estimation. The existing allocation is
s = round(numVectors * sketchFrac / 2), t = numVectors - s. There are
s + r + t equivalent vector products in up to three block calls. `numVectors`
is not a strict product budget. Rank-deficient sketches are supported.

Hutch++ estimates have sampling uncertainty. Non-finite, numerically
non-positive estimates, or estimates below the retained non-negative spectral
sum, cause a warning and `varProps = NA`; increase `numVectorsTrace` and
investigate conditioning. Other positive estimates still have random error.
No confidence interval is claimed. `attr(pc, "diagnostics")` records the
measured symmetry error, thresholds, sketch rank and optional trace estimate.

Tests and check commands are described in [tests/README.md](tests/README.md).
The small explicit-matrix example is in
[running_examples/centred_pca.R](running_examples/centred_pca.R).
