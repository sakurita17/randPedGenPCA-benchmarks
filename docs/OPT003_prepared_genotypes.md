# OPT003: genotype blocking and reusable preparation

Implemented and tested locally on21November2026. This is a scientific source
change after OPT002; historical source bundles and Eddie libraries remain intact.

## Source versions

- Reference pedigreeTools:4820a1eaffb825c7a5b64f42a1adf0c4d9d4aec6,v0.2.0.9003.
- Updated pedigreeTools:3f1fbc4,v0.2.0.9004.
- Reference randPedGenPCA:a85ab852f67ea2d9f2165a689fc298a4833d958b,v0.0.0.9003.
- Updated randPedGenPCA:44af2a2,v0.0.0.9004; requires pedigreeTools>=0.2.0.9004.

The source repositories retain the original commits. No global Mac installation,
Eddie library, existing output or running job was replaced. New packages were
installed in output/production_genomic_20261121/R-library for tests only.
Unrelated user changes in RandPedGenPCA/randPedPCA and notes were preserved.

## Changes

1. pedigreeTools/R/utils.R:blockOperation now honors block_size for ordinary,
   sparse and file-backed matrices. Only extracted sparse blocks become dense;
   full genotype or pedigree factors are not densified by this change.
2. pedigreeTools/R/prepared-genotypes.R:exported prepareGx validates and centers
   blocks once. It creates a self-contained prepared_genotypes snapshot holding
   all centered blocks, frequencies, global denominator, dimensions and IDs.
   No raw source is retained in this object. Internal bindings are locked, and
   RDS serialization preserves the snapshot. Rebuild for changed data/settings.
3. pedigreeTools/R/genomic.R:getGx accepts either raw genotypes or a prepared
   snapshot as M. Prepared products reuse blocks and global scaling; ridge
   epsilon is applied to each product. Raw matrices use bounded blocks without
   persistent caching. getHx accepts the same snapshot through its M argument.
4. randPedGenPCA/R/utils.R:observed frequencies are reused from an observed
   snapshot instead of attempting colMeans on the prepared container. The same
   M snapshot flows through the existing operator to Hutch++ and PCA.

No automatic large allocation: caching is explicit. All cached blocks remain in
RAM; this is not an out-of-core cache. prepareGx supports fixed0.5, observed and
supplied frequencies. Blocks share a single denominator; missing centered values
are zero-imputed as before. No per-individual missingness adjustment, change to
G's definition, explicit G or alternative inbreeding algorithm was introduced.
The operator still traverses every cached block for each product; it avoids
repeated raw dosage validation/centering, not the matrix multiplications.

## Use with the updated packages

```r
# Li, M and their ID order must be the intended fixed study inputs.
prepared <- pedigreeTools::prepareGx(
  M, centred = "0.5", blockSize = 500L, na.rm = TRUE
)
set.seed(123)
fit <- randPedGenPCA::rhpca(
  Li, M = prepared, centred = "0.5", centredH = FALSE,
  rho = 5L, q = 4L, l = 20L, numVectorsTrace = 50L,
  solver = "reduced"
)
```

Preparation is outside rhpca in this example. Performance comparisons must add its
cost to total runtime. Within rhpca, the identical snapshot is used for trace
estimation and randomized PCA. hutchH also accepts it directly; match centering
and missing-data policy. getGx(prepared,X) inherits the prepared centering policy
when omitted. A full genotype cache for g10k/m50k has about3.73GiB double payload,
plus overhead; holding the original integer M adds about1.86GiB. cache_bytes
reports centered-block object sizes, not whole-process peak RSS.

## Validation

Both full package test suites passed, including new tests for all three centering
rules, missing values, vector widths, final partial blocks, sparse extraction,
scaling, changed data/settings, ID order, locked bindings and RDS restoration.
Full rhpca comparisons cover both Masuda solvers and both H-centering settings,
with the same seed, eigenvalues, sign-aligned scores, explained proportions,
Hutch++ trace, complete output IDs and final RNG states. An additional manual
big.matrix check passed for fixed and observed centering. BEDMatrix was not
installed locally; its backend-specific I/O was not tested in this run.
A pre-existing Matrix coercion deprecation notice appeared in pedigree tests;
there were no test failures. Initial test startup used an incomplete library
path; rerunning with the isolated library prepended to existing paths passed.

Local production-package comparison:validation/genomic_prepared/compare_packages.R.
Three fresh processes per variant;g1000/m4000, six different20-column RHS matrices,
fixed0.5 centering,block500,epsilon0.01. Preparation is included. Raw M stays
available for all variants. Thread limits requested; no profiler enabled.

| Genomic implementation | Median total | Median peak process RSS |
| --- | ---: | ---: |
| Frozen original getGx | 1.355s | 428.55MiB |
| Updated raw getGx, bounded blocks | 1.211s | 412.47MiB |
| Updated getGx with prepared blocks | 0.746s | 352.78MiB |

Maximum relative product error:1.5262e-15. Prepared version used about44.9% less
measured time in this small test. Peak RSS is whole-worker memory, not cache size.
These short local operator measurements do not establish the full large PCA
speedup or representative uncertainty. Raw results and exact installed-library
hashes:reports/OPT003_genomic_20261121/; larger raw artifacts remain in output/.
Earlier standalone prototype full-PCA checks are separate supporting evidence.

## Eddie handoff status

A frozen actual-package workflow is now prepared as bundle08_A1_OPT003_genomic_20261121;
see docs/OPT003_analysis_plan.md. No remote job has been submitted.

OPT003 has NOT been installed or measured on Eddie. The previous frozen archive
07_A1_genomic_prepared_20261121 is a standalone prototype comparison and does not
contain these new package commits. Do not describe it as an OPT003 package test.
The next matched A1 comparison must snapshot/install these new versions into a
separate versioned library and preserve the old A1 library as the reference.
Use the saved n20k/g10k/m50k input (also the genotype matrix in the n1m expansion),
record full Li construction separately and reuse it for the genomic comparison.
Measure preparation+Hutch+++PCA, process peak RSS and paired numerical checks.
The n1m inbreeding cost remains a separate target; no claim of reducing its first
construction time is made here.
