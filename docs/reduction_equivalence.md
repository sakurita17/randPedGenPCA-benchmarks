# Verification of the reduced Masuda and H operators

This note distinguishes algebraic equivalence, finite-precision verification,
runtime improvement and scientific novelty. PCA eigenvalue/score comparisons
alone do not establish equivalence of the underlying operator for arbitrary X.

## Algebraic statement and assumptions

Let Li be a nonsingular inverse relationship factor, B = Li' Li = inverse(A).
Let g denote the ordered genotyped indices. Retain g and its complete nonzero
row-dependency closure K in Li; let D be the dropped indices. Every dependency,
including arbitrarily small nonzero entries, must be retained. The condition is

```text
g is a subset of K; Li[K,D] = 0.
```

Permuting rows and columns together gives

```text
Li = [ P  0 ]
     [ R  S ]
```

Nonsingularity of Li and this block-triangular structure imply that P and S are
nonsingular (with the empty-block boundary cases understood). Block inversion
then gives

```text
inverse(Li) = [ inverse(P)                         0     ]
              [ -inverse(S) R inverse(P)   inverse(S)   ]

A[K,K] = inverse(P) inverse(P)' = inverse(P' P).
```

These inverse symbols are a derivation, not production code. Therefore,
using P=Li[K,K] preserves A[g,g] exactly in real arithmetic and hence preserves
inverse(A[g,g]) X for every X. The reduced precision block is obtained from P;
it is not an arbitrary principal submatrix of the original precision block.

The Schur product evaluated by Masuda is, for u=non-genotyped indices,

```text
inverse(A[g,g]) X = B[g,g] X - B[g,u] solve(B[u,u], B[u,g] X).
```

The same identity applied to the reduced factor P gives the same genotyped
product, although the internal solve and vector w have fewer dimensions.

The complete hybrid operator can be written

```text
H = A + A[:,g] inverse(A[g,g]) (G-A[g,g]) inverse(A[g,g]) A[g,:].
```

The implementation leaves full-pedigree A products, G, centering and regularization
unchanged. Replacing only the genotyped inverse products by equal products
therefore preserves H X for every X. Applying the same full-pedigree centering
C on both sides also preserves C H C X. Final PCA still includes all individuals.

This is a standard block-factor/marginalization argument. It does not apply if
the closure is truncated by generations, small nonzero dependencies are dropped,
Li is singular, or individual ordering is changed inconsistently.

## Numerical protocol fixed before observing results

The direct comparison uses

```text
relative_error = ||Y_reduced - Y_original||F / ||Y_original||F
```

and the same definition for H X and C H C X. The predeclared relative tolerance
is **1e-10**, not the looser PCA-level screening threshold used in OPT-002.
If the reference norm is exactly zero, relative error is undefined and is
recorded as NA; absolute Frobenius error must then be at most **1e-12**. No
denominator floor hides relative errors on small but nonzero outputs.

For Y=inverse(A[g,g])X we also check ||A[g,g]Y-X||F / ||X||F independently,
applying A via sparse triangular solves and selecting genotype rows. No dense
full-pedigree A or H is formed on the 20,000-animal cases.

Three seeds (123,124,125) generate seven probe kinds: Gaussian one-column and
20-column inputs, 17-column Rademacher blocks, constants, zeros, scaled
Gaussian blocks and coordinate columns. Original and reduced operators receive
the same ordered X within each comparison. Genotype and full-pedigree products
have different required row dimensions; their probes are saved separately.

## Independent references and structural checks

- The unreduced cached reference is loaded from the frozen OPT-001 source,
  pedigreeTools commit `2977ee9`. It uses a full-system factor and no dependency
  reduction. Caching does not change the mathematical original product.
- A representative 20-column block in every case also compares this reference
  with untouched pre-cache source from commit `3d8914d`, which rebuilds/solves
  the original full system. This anchors the cached reference in original code.
- Four small 80-animal fixtures check terminal-generation genotypes, reordered
  genotypes, founder-only genotypes, and all-genotyped animals. Dense A[g,g]
  solves and an independently assembled dense H are used only for these cases.
  G is constructed directly from centered dosages and the ridge, independently
  of getGx. Full dense reference creation is guarded by n <= 200.
- Real cases use the unchanged saved 20,000-animal pedigree with 500 and 4,000
  genotyped individuals. Genotype probes call the current Masuda kernel with the
  production context. H/CHC probes call the actual installed PCA operator factory
  with the production default, not a replacement test implementation.
- Every case verifies all genotyped IDs retained and exactly zero nonzeros in
  Li[K,D]. For the actual pedigree factors, zero upper-triangle entries and
  nonzero finite diagonal entries independently establish nonsingularity.

Production versions tested: pedigreeTools `4820a1e` (0.2.0.9003) and
randPedGenPCA `a85ab85` (0.0.0.9003). All computations use the same current R and
Matrix environment, recorded in session_info.txt; frozen source is evaluated
under that environment rather than claiming to reproduce an archived binary.

## Results

All **1,146 product/equation checks** passed without relaxing tolerances.
Each real-case operator comparison has 21 probe blocks (three seeds x seven
types). Maximum relative Frobenius errors for nonzero reference products:

| Genotyped | inverse(A[g,g]) X | H X | C H C X |
|---:|---:|---:|---:|
| 500 | 1.719384e-14 | 2.488102e-14 | 2.727766e-14 |
| 4,000 | 2.579321e-14 | 6.899392e-15 | 1.678263e-14 |

The largest checked equation residual ||A[g,g]Y-X||F / ||X||F across all cases
was **1.833239e-14**. Closure cross-block nonzero counts were exactly zero.
Retained counts were 12,171 and 16,954 for the real cases. Floating-point
products need not be bitwise identical; algebraic exactness is supported by
the proof, while these results validate its implementation on the tested inputs.
Conditioning can affect numerical errors on other inputs; finite tests alone
are not a universal proof or a guarantee for ill-conditioned problems.

## Reproduction and artifacts

```sh
Rscript validation/verify_reduced_operators.R output/operator_equivalence_repeat
```

This performs real numerical work, including representative original uncached
solves. Use a new directory. Raw probes, representative products, small fixtures,
protocol and session are retained there. The default command uses the two saved
genotyping datasets; optional positional paths can select other datasets.

`reports/validation/reduced_operators/` contains the shareable HTML, full error
table, grouped summary, structural checks, hashes and source-version record.
Original datasets and all earlier timing/profile results are preserved. This
verification changes no production numerical code or default policy.

## Prior literature and paper claims

Ancestral restriction and reusing sparse factors should **not** be claimed as
new mathematical inventions of this implementation:

- Masuda et al. (2017), Journal of Animal Science 95(1):49–52,
  https://doi.org/10.2527/jas.2016.0699, explicitly formulate the genotyped-plus-
  ancestor pedigree and store sparse components/factors before repeated products.
- Colleau et al. (2017), Genetics Selection Evolution 49:87,
  https://doi.org/10.1186/s12711-017-0363-9, describe indirect Gx/Hx products and
  restriction of the genotyped inverse calculation to genotyped individuals
  and their ancestors.

Masuda's cited PCG is the outer mixed-model solver, with a direct sparse solve
inside the genotyped inverse product. Our experimental PCG replaces the inner
block solve; these placements must not be conflated.

The defensible current statement is that this R implementation applies known
indirect products within the randomized-PCA/Hutch++ workflow, verifies the
operator identities and documents practical time/memory improvements. Any
novelty claim about the complete workflow requires a broader literature review.
Two genotype counts at fixed total n also do not establish general scaling in n.
