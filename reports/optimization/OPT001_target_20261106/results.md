# Factorization reuse: target-size results

Measured on 6 November 2026, on the Mac, without a profiler. Same fixed 20,000-animal pedigree and 1,000 markers; three fresh single-threaded runs per frozen version and dataset. Neither version applies dependency reduction.

| Genotyped | Original median PCA (s) | Cached median PCA (s) | Speedup | Time reduction |
|---:|---:|---:|---:|---:|
| 500 | 113.420 | 7.827 | 14.49x | 93.1% |
| 4000 | 60.251 | 6.488 | 9.29x | 89.2% |

All 30 paired checks of d, u, x, sdev and varProps passed all.equal at the predeclared tolerance 1e-8; observed maximum absolute difference was zero. All twelve fit outputs retain all 20,000 original pedigree IDs in order and five components.

Peak RSS medians were 849.8 versus 847.1 MiB (500 genotyped) and 1020.4 versus 878.0 MiB (4,000). The first case provides little evidence of a memory reduction. Process RSS varies; the main improvement demonstrated here is elapsed time.

The selected Matrix 1.7.1 solve method requests sparse permuted simplicial Cholesky (LDL-transpose), with LU fallback, then solves with the factor. Reusing that preparation avoids repeated block construction and factorization. The saved dispatch definition is not a per-call runtime trace.

These are measurements of frozen original versus frozen OPT-001, not of the current reduced default. The earlier OPT-002 7.752-to-2.982-second result measured the additional reduction benefit after factor reuse. Measurements across versions/dates must not be joined into a single speedup.

The separate reduced implementation keeps full A products and full H input/output. Direct full-H operator checks are in reports/validation/reduced_operators. It does not restrict the PCA to the retained ancestor subset.
