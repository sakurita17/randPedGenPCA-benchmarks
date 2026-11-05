# One production implementation

The production route is **exact dependency reduction followed by cached direct
factorization**. It is the same route for every pedigree/genotyping size; no
threshold chooses separate implementations for 500 versus 4,000 animals.

In the final timed runs, the direct backend was CHOLMOD (`dCHMsimpl`), with one
factorization per PCA. See the [backend audit and Strandén et al. reference](reduced_cholmod.md).

1. Compute the sparse inverse relationship factor Li once.
2. Retain genotyped individuals and their full dependency closure in that factor.
3. Build the resulting non-genotyped precision block and factor it once.
4. Reuse the same prepared context for Hutch++ and every PCA operator product.
5. Return PCA scores for the full original pedigree.

If every individual is needed by the closure, it naturally retains the full
factor. If no non-genotyped solve is needed, it skips that solve. These are
ordinary boundary cases of the same algorithm, not separate user choices.
Production code never computes the explicit inverse of the precision block.

## Use

With randPedGenPCA 0.0.0.9003 and pedigreeTools 0.2.0.9003 installed, restart the
RStudio R session and call PCA normally:

```r
set.seed(123)
fit <- randPedGenPCA::rhpca(
  ped, M, rho = 5, q = 4, l = 20, numVectorsTrace = 50
)
attr(fit, "diagnostics")$solver$method # "reduced"
```

The caller does not choose a strategy for each dataset. Standalone Hutch++ and
the profiler use the same default. Low-level pedigreeTools interfaces retain
their generic/reference behavior for compatibility; the PCA/Hutch++ policy is
centralized in makeHxOperator.

## Experimental references and reproducibility

Unreduced Cholesky and PCG remain explicit options for experiments/regression
checks. The OPT-002 comparison script always supplies each strategy explicitly,
so its historical measurements are unaffected by changing the production default.
The OPT-001 worker now explicitly pins Cholesky when the loaded API offers a
solver argument, preserving that experiment's uncached-versus-cached meaning.

The observed OPT-002 results motivating this default are recorded unchanged in
`reports/optimization/OPT002/`. The new default is tested against explicit
reduction on different genotype subsets, H/CHC, pedigree/factor input and Hutch++.
The existing algorithm, centering, rank and score-scaling tests are retained.
Original scientific measurements and source commit IDs are not relabelled.

This selection uses the measured time, memory and accuracy on the project's
saved inputs. It does not claim that one solver must win for all future hardware
and pedigree structures. The mathematical production route is nevertheless one
fixed implementation, independent of the input size.
