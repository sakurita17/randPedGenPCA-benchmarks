# OPT003: completed matched Eddie results

23 November 2026. Job62620969 exited0 on node1i25. Evidence is transcribed from user-pasted CSVs and scheduler email; raw worker files have not yet been downloaded.

## Experiment

Saved A1 population:20,000 pedigree animals,10,000 genotyped,50,000 markers. Same input and full Li for every worker. Genotype centering0.5,H uncentered,epsilon0.01,rho5,q4,l20,50trace vectors,block500,seed123,one requested thread. Three independent processes per cell, all variants on the same node in randomized matched order. Reference refers to frozen genomic handling with optimized Masuda, not the old repeated-solve Masuda implementation.

## Main comparison

| Masuda solver | Genomic variant | Median total (s) | Median peak RSS (GiB) | Speedup versus reference |
| --- | --- | ---: | ---: | ---: |
| cholesky | reference | 575.163 | 19.14 | 1.00x |
| cholesky | blocked | 518.796 | 3.72 | 1.11x |
| cholesky | prepared | 91.158 | 8.36 | 6.31x |
| reduced | reference | 572.154 | 15.39 | 1.00x |
| reduced | blocked | 525.277 | 3.73 | 1.09x |
| reduced | prepared | 90.683 | 8.37 | 6.31x |

Prepared genotypes reduce median measured total time by about84.15% for both solvers. Preparation is included, not hidden. With reduced Masuda, total falls572.154 to90.683seconds; with cached full Cholesky,575.163 to91.158seconds. Blocking alone gives1.09–1.11x speedups and the lowest peak RSS. Prepared caching uses more RAM than raw blocking, but less than the frozen whole-matrix reference. This is the expected speed/memory tradeoff, not a claim that caching always minimizes memory.

## Where time is saved

With reduced Masuda: genotype preparation56.119s, solver preparation4.998s, Hutch++9.921s, randomized PCA19.751s (component medians need not sum exactly to total90.683s). The frozen reference needs189.363s for Hutch++ and377.648s for PCA. The fixed seven-column Gx probe falls62.230 to2.502s, about24.87x. These probes are outside algorithm totals and are not cumulative getGx costs for the entire PCA.

The prepared total times91.158s versus90.683s differ by only0.475s between solvers. Their IQRs are0.9635s and1.1825s. This case does not support a strong claim that reduction adds a meaningful speed advantage after genotype optimization. Keep the separate earlier large-pedigree evidence for the purpose of reduction.

## Numerical evidence

All18 workers and12 paired comparisons passed. Gx relative error4.4811e-16; Hx at most5.8118e-16; eigenvalues at most3.1264e-16; sign-aligned scores at most4.2655e-15; subspace residual at most2.52892e-14. Row IDs, RNG states, solver dimensions and factor classes matched; score scaling error was zero. This establishes numerical agreement with the frozen randomized algorithm on this population, not exact-PCA accuracy or equality bit-for-bit.

## Timing boundaries and provenance

Total includes genotype and solver preparation,Hutch++ and randomized PCA. Shared full-Li construction, input/hash checks, startup, serialization and extra validation probes are excluded. Li construction was measured separately, but shared_setup.csv has not been pasted/downloaded. Process peak RSS includes whole workers, including validation. Scheduler wall2h30m30s is the whole18-worker job plus overhead, not a single PCA runtime. The million-animal inbreeding cost remains a separate first-time preparation issue.

## Decision and next evidence

Prepared genotypes are the preferred speed option for this tested population when about8.4GiB worker peak RAM fits the available budget. Raw blocking is the lower-RAM alternative at about3.7GiB. Keep explicit opt-in and the frozen reference. Next collect the raw CSVs/session metadata, then prepare one matched million-animal confirmation with the reduced solver and one saved full Li. Do not rerun the expensive full-system factorization or the entire pedigree-size series. Large gains observed here must not be extrapolated numerically to n1m.

The prior Monday meeting PDFs predate OPT003 and this result; they have not been regenerated in this evidence-ingestion step.
