# Prepared genotype operator: controlled prototype

This experiment follows the n1m Eddie profile. It does not modify package sources,
installed libraries, frozen study bundles or submitted jobs. Existing exploratory
work in validation/evaluate_genomic_storage.R and docs/genomic_storage_evaluation.md
is preserved separately.

## What changes

The existing operator validates and centers genotype data on repeated getGx calls.
The prototype validates and centers ordinary matrices once, in marker blocks,
and retains all centered double blocks for repeated products. It uses the same
fixed p=0.5 formula: G X = sum_b Z_b (Z_b' X)/(m/2) + epsilon X.
This supports only the study's fixed genotype centering; observed/supplied allele
frequencies are not implemented. NA entries become zero after centering when
na.rm=TRUE. It is an experimental explicit context, not a public API replacement.

Raw M must stay immutable. A context is tied to its genotype matrix, ID order,
marker set, centering and epsilon. Rebuild when these change. Inputs for public
package integration must be validated; the isolated test wrapper is only a way
to compare getHx with an injected genomic operator. No namespace is patched.

Blocking bounds preparation temporaries, but ALL centered blocks remain in RAM.
At g=10,000/m=50,000, their double payload is about 3.73 GiB; retaining raw integer
M adds about 1.86 GiB before other objects and temporaries. object.size(cache) is
not process peak RSS. A Matrix RHS may be converted to an ordinary g-by-probe
matrix; no Li or sparse precision factor is converted.

## Reproduce locally

From the benchmark root, with pedigreeTools installed and its neighboring source
checkout present:

```bash
Rscript --vanilla validation/genomic_prepared/evaluate.R output/genomic_prepared_NEW
```

Use a new output path. It saves copied source, hashes, session info, numerical
checks and paired timings. Existing output is never overwritten. Production
package changes are not required. This uses current neighboring source copies;
source hashes establish which local version was tested. It is not proof that
this is the identical installed Eddie binary.

## Evidence, 21 November 2026

Successful artifacts: output/genomic_prepared_20261121_v2/ and tracked summary
reports/genomic_prepared_20261121/. The first attempt is preserved in
output/genomic_prepared_20261121/: full-H comparison revealed a dense Matrix RHS
from the solver; prototype support for this RHS was added before the successful
run. Large sparse pedigree objects remain sparse.

All 44 checks passed relative Frobenius tolerance 1e-10 with dimensions and
dimnames equal. Checks compare baseline Gx, an independent explicit small G,
and full Hx for cholesky and reduced, five seeds, centered and uncentered H,
missing genotypes, single/multiple RHS and short final blocks. This is operator
validation, not a new Hutch++/PCA approximation-accuracy study.

Exploratory timing uses g=1,000, m=4,000, six different RHS matrices of width20,
three repetitions, randomized paired order, same process and input. Thread limits
are requested. Median preparation-plus-products: existing 1.165 s; prepared
0.638 s (about45.2% less,1.83x). The cache is about30.52MiB by object.size.
Do not extrapolate this short local timing to an Eddie speedup. No process peak
RSS, fresh-process timing, large input or complete PCA comparison was measured.

## Next gate before integration

1. Preserve the current package/version as the reference.
2. Compare the same saved A1 g10k/m50k input, seed and probe sequence in fresh
   processes: baseline versus prepared operator. Include preparation, all
   products, process peak RSS, input/source hashes and three repetitions.
3. Reuse the exact full Li when measuring genomic changes; report the original
   Li construction cost separately. This isolates getGx from the measured
   2h46m inbreeding setup cost rather than hiding it.
4. Validate full Hx, Hutch++ trace, eigenvalues, subspaces, score convention and
   all n rows in a small end-to-end test before claiming PCA equivalence.
5. Measure a complete matched Eddie PCA before adopting the prototype in the
   packages. No new remote job is submitted by these files.

## Completed end-to-end checks and fresh-process measurements

Additional scripts: full_operator.R constructs a private prepared H operator;
worker.R runs the unchanged installed Hutch++ and randomized PCA against either
the existing production operator or the prepared operator. run.R constructs a
full Li once, records the preparation separately, hashes its RDS and reuses the
same factor for every worker. Package sources and installed namespaces are not
modified. The candidate uses the same getHx function body in an isolated function
environment; only the genomic product is replaced. Both Masuda solvers are tested.

Commands, using NEW output paths:

```bash
Rscript --vanilla validation/genomic_prepared/run.R local output/full_small_NEW
Rscript --vanilla validation/genomic_prepared/run.R medium output/full_medium_NEW
```

Small correctness case: n200/g100/m251 with NA; three seeds123/456/789, both H
centering settings, both solvers, both genomic variants:24 fresh workers,12 paired
comparisons. All passed. Setup overhead makes the prepared version slower at this
size; these subsecond results are not a claim of universal improvement.

Medium case: n2000/g1000/m4000 with NA; three repetitions of seed123, uncenteredH,
both solvers, both variants:12 fresh workers,6 paired comparisons. All passed.
Timed total includes genomic/Masuda preparation, Hutch++50 vectors and randomized
PCA(rho5,q4,l20). Shared Li construction is recorded separately. Input reads,
hash checks, R startup, serialization and extra post-fit validation are excluded
from algorithm timing but included in process peak RSS where applicable.

| Solver | Existing median total | Prepared median total | Existing median peak RSS | Prepared median peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Cached full Cholesky | 2.005 s | 1.202 s | 547.83 MiB | 384.56 MiB |
| Reduced + cached Cholesky | 1.952 s | 1.212 s | 549.72 MiB | 389.89 MiB |

These short local timings are supporting evidence, not an Eddie speedup estimate.
Each timing cell uses three independent processes with randomized paired order,
identical inputs and seed; thread limits are requested. Peak RSS covers whole
workers, including additional post-fit Hx validation. No explicit G/H is built
at these medium or large sizes. Accuracy is measured as equivalence to the existing
randomized algorithm, not agreement with exact PCA of the full large matrix.

Checks: full Hx relative Frobenius error<1e-10; Hutch++ trace, eigenvalues, sign-
aligned scores, explained proportions and subspace residual<1e-6; identical row
IDs and final RNG states. Subspace residual avoids allocating an n-by-n projector.
Validation fails before a PASSED marker if any check is nonfinite or outside tolerance.
Current results: reports/genomic_prepared_full_20261121/. Raw artifacts remain in
output/genomic_prepared_full_{local_20261121_v2,medium_20261121}/. The first attempt
is retained separately: macOS sandbox blocked /usr/bin/time resource statistics;
a permitted run subsequently completed. No failed attempt is counted as a replicate.

## Ready-to-submit matched Eddie comparison

Bundle: output/07_A1_genomic_prepared_20261121.tar.gz. Build using
validation/make_genomic_prepared_bundle.R. It contains scripts, frozen checksums
and the expected original A1 source manifest; no genotype data or package installs.
It reuses the saved A1 n20k/g10k/m50k population, the same genotype matrix used in
the pedigree expansion study. This isolates genomic changes without recomputing
inbreeding for a million-animal pedigree. It is not itself an n1m benchmark.

One scheduler job runs twelve sequential fresh-process workers: three paired
repetitions × two genomic variants × two Masuda solvers. Genotypes centered0.5,
H uncentered, seed123, rho5,q4,l20,50trace vectors,one requested thread,block500.
Resources:h_rss64G,h_rt8h. Email sent at completion/abort. No job has been submitted
by the local preparation code. Existing A1 input, source and installed-library
hashes are verified before execution; worker inputs/factor/library files are
checked again. Numerical checks match the local workflow. The original source
and frozen installed libraries remain unchanged.

From the Mac repository root:

```bash
scp output/07_A1_genomic_prepared_20261121.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

Then on Eddie:

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
tar -xzf 07_A1_genomic_prepared_20261121.tar.gz
cd 07_A1_genomic_prepared_20261121
bash validation/genomic_prepared/submit.sh
```

Monitor with qstat -u "$USER" and tail -n30 gx_prepared_A1.oJOBID (replaceJOBID).
Final evidence:study/PASSED,study/checks.csv,study/summary.csv,
study/measurements.csv,study/shared_setup.csv and worker .time.txt process logs.
Do not infer success merely from an empty qstat or a scheduler email title.
Duplicate submission is blocked by submitted/. A failed attempt is preserved;
inspect its logs before preparing any new attempt. h_rt is a scheduler budget,
not a deliberate per-method timeout or an intrinsic feasibility limit.
