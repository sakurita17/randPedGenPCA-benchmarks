# Running tests

Tests require the development version of `pedigreeTools` exporting `getHx`
and `getGx`, and `testthat >= 3.0.0` (a recent version supporting
`local_mocked_bindings` is needed for injected-operator tests).

From the RandPedGenPCA repository root, test the working source:

```r
Sys.setenv(RPGPCA_ROOT = normalizePath("randPedGenPCA/R"))
testthat::test_dir("randPedGenPCA/tests/testthat", reporter = "summary")
```

The package also has a standard `tests/testthat.R` entry point for installed
package checks; unset `RPGPCA_ROOT` when checking an installed build:

```sh
R CMD build randPedGenPCA
R CMD check --no-manual randPedGenPCA_0.0.0.9000.tar.gz
```

Tests cover both H and CHC, all genotype-centring modes, reordered genotype
IDs, q = 0 and power iterations, eigenvalues and eigenspace projectors,
eigenvalue-scaled score products, numerical rank, negligible and
substantial asymmetry, PSD validation, unreliable traces and Hutch++
consistency. Trace accuracy uses independent reproducible seeds and a
four-standard-error bound on the sample mean, plus a 5% relative bound.
No dense relationship matrices are constructed by production PCA code.
