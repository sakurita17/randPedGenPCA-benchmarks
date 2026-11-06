# Target-size comparison of factorization reuse

## Question and fixed protocol

This experiment answers Gregor's question about the change in **total algorithm
runtime** from repeated sparse solves to factorizing once and reusing the factor.
It does not mix that change with dependency reduction.

- Original commits: pedigreeTools `3d8914d` and randPedGenPCA `f1b8a45`.
- Cached commits: pedigreeTools `2977ee9` and randPedGenPCA `b12eb49` (OPT-001).
- Neither implementation reduces the pedigree or auxiliary system.
- Same saved pedigree of 20,000 animals, ten generations of 2,000, 1,000 markers.
- Genotyped cases: 500 and 4,000; nested subsets from the last two generations.
- Uncentered H; genotype centering 0.5; epsilon 0.01; rho=5; q=4; l=20;
  trace vectors=50; seed=123.
- Three repeats per version per dataset, in fresh R processes and alternating
  order; one computational thread. Cases run sequentially to avoid competition.
- No profiler. PCA elapsed time includes inverse pedigree factor construction,
  trace estimation and PCA, including first-time factor preparation. Input/source
  loading, package installation and output serialization are excluded.
- Whole-process peak RSS from `/usr/bin/time`, separately from PCA elapsed time.
- Paired d, u, x, sdev and varProps comparisons use all.equal tolerance 1e-8,
  declared before the target measurements. Failed checks invalidate speedup claims.
- All score matrices must retain all 20,000 individual IDs in original order.

The exact frozen versions are installed only into isolated temporary dependency
libraries. No working scientific code, user package library or input RDS is
changed. Worker source snapshots and dependency function bodies identify the
executed code. Frozen source runs under the current recorded R/Matrix environment.

## Reproduction

Use new output directories for each attempt:

```sh
Rscript validation/run_factorization_comparison.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  output/OPT001_target_repeat_g500 3 FALSE frozen_opt001

Rscript validation/run_factorization_comparison.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  output/OPT001_target_repeat_g4000 3 FALSE frozen_opt001

Rscript validation/render_factorization_report.R \
  reports/optimization/OPT001_target_repeat \
  output/OPT001_target_repeat_g500 output/OPT001_target_repeat_g4000
```

`frozen_opt001` selects the first cached implementation. Omitting this argument
preserves the existing working-snapshot workflow, which pins `solver='cholesky'`
if the newer API supports solver selection. These are distinct source policies.

## Keep the two optimization questions separate

1. **Original versus cached:** how much does avoiding repeated block construction
   and factorization improve total runtime? This experiment.
2. **Cached full versus cached reduced:** how much does the exact auxiliary
   reduction add? The separate OPT-002 experiment; 7.752 to 2.982 seconds for
   the saved 500-genotyped case.

The latter is not the answer to the first question. Historical Eddie timings,
profiled sampling totals and unprofiled Mac timings must not be mixed to compute
a speedup. Medians from different source versions/days are not a matched sequence.

Reduction only affects the auxiliary inverse(Agg) product. Full A products and
all rows of the H operator retain the original pedigree. The separate
[operator verification](reduction_equivalence.md) validates complete H products
in addition to checking the number of output rows. The production API already
exposes `solver='cholesky'` and `solver='reduced'`.
