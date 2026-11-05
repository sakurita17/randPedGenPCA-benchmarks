# Reduced Masuda products with CHOLMOD

## Position in the comparison

`reduced + CHOLMOD` is the existing reduced method, now explicitly identified by
its numerical backend. It is not a fourth strategy. Counting it twice would
duplicate the same implementation and measurements.

The three strategies remain unreduced cached direct factorization, unreduced
matrix-free PCG, and exact dependency reduction with cached direct factorization.
CHOLMOD is a sparse factorization library, not a different pedigree reduction.

## Evidence from the actual measured runs

`reports/optimization/OPT002/backend_audit.csv` inspects saved diagnostics from
all 18 final timed runs, preserving their checksums. All six reduced runs and
all six unreduced cached direct runs used `dCHMsimpl`, a `CHMfactor` subclass,
and recorded one factorization per PCA. The remaining six runs used PCG.
The audit rejects successful nonempty direct systems without a CHOLMOD factor.

The recorded scientific source calls:

```r
Matrix::Cholesky(Ainv11, perm = TRUE, LDL = TRUE, super = FALSE)
```

This requests permuted simplicial LDL-transpose factorization. Production code
has a sparse LU fallback if Cholesky fails; that fallback was not used by these
audited runs and must not be described as CHOLMOD in a future result.
Future experiment workers record `factor_class` and `factor_backend` directly
in measurement.csv. Historical timing CSVs are unchanged.

Recreate the saved-diagnostics audit using a new output filename:

```sh
Rscript validation/audit_solver_backends.R output/backend_audit_repeat.csv \
  output/OPT002_final_n20000_g500_20261105 \
  output/OPT002_final_n20000_g4000_20261105
```

## Literature and limits of correspondence

Strandén, Matilainen, Aamand and Mäntysaari (2017), *Solving efficiently large
single-step genomic best linear unbiased prediction models*, Journal of Animal
Breeding and Genetics 134:264–274, [doi:10.1111/jbg.12257](https://doi.org/10.1111/jbg.12257),
describe three approaches for the non-genotyped precision-block solve: iteration
on pedigree (IOP), an explicitly stored sparse matrix with PCG (IM), and CHOLMOD
direct factorization (CM). Their methods section describes restricting the
pedigree work to non-genotyped ancestors and factoring once before repeated solves.

This supports our reduced sparse direct route. It does not establish that our
implementation exactly reproduces their software, ordering, supernodal settings,
preconditioners or ssGBLUP/APY experiment. Our matrix-free R PCG implementation
is not automatically a reproduction of their IOP implementation. We compute H
products for randomized PCA; their application solves mixed-model equations.

The implementation-specific algebraic proof and 1,146 direct product/equation
checks are documented in [operator equivalence](reduction_equivalence.md).
Measured comparisons currently cover a fixed n=20,000 pedigree with 500 or
4,000 genotyped animals. They do not establish scaling to a million animals.
The earlier n=100,000 runs used older code and cannot be relabelled as timings
of this optimized route. A larger-size comparison needs a saved input, fixed
seed, recorded factor backend, equivalence checks, and fresh time/RSS measurements.
