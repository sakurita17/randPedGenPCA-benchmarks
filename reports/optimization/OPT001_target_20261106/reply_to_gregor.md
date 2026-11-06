Thank you, Gregor. I have now measured the original implementation against the first cached-factorization version, without pedigree reduction in either version.

Both use the same 20,000-animal pedigree, 1,000 markers, seed and PCA settings. These are median unprofiled total PCA times over three fresh single-threaded runs per version:

| Genotyped animals | Original repeated solves | Factorization reused | Speedup | Time reduction |
|---:|---:|---:|---:|---:|
| 500 | 113.420 s | 7.827 s | 14.49x | 93.1% |
| 4,000 | 60.251 s | 6.488 s | 9.29x | 89.2% |

The timed PCA call includes pedigree-factor construction, trace estimation, factor preparation and PCA. Eigenvalues, eigenvectors, scores, standard deviations and variance proportions had zero observed numerical difference in all paired comparisons. Every output retained all 20,000 individuals in their original order.

I also checked the original solve dispatch in Matrix 1.7.1: it requests sparse Cholesky, then solves with that factor. The improvement comes from retaining the preparation across products, rather than changing a dense solver to a sparse solver.

Regarding reduction, I agree that restricting the whole analysis to ancestors would change the question. Our reduction only affects the auxiliary Masuda calculation of inverse(Agg) X. A products still use the original full pedigree factor, and the H operator retains every animal. We checked full HX products against the unreduced reference; maximum relative errors were 2.49e-14 and 6.90e-15 for the two datasets. The existing solver='cholesky' and solver='reduced' arguments expose the choice.

The earlier 7.75-to-2.98-second comparison measures the additional reduction benefit after factorization reuse; it is separate from the comparison above.
