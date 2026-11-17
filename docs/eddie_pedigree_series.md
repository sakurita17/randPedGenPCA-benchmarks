# Experiment A: nested pedigree expansion, A2–A7

**17 November recovery notice:** original A3 task62244391.5 was killed by an
enforced h_rss limit despite its h_vmem=64G request. A2 passed; A3 repetitions1–4
passed. Use [the RSS recovery](eddie_rss_recovery.md), preserving accepted work.
Current shell templates request h_rss for future NEW bundles, but the original
frozen archive and its resource descriptions below are historical and unchanged.
Do not repeat the all-series submission or edit the old frozen workers.

Prepared on **17 November 2026**. This guide covers only increasing pedigree
size. Experiments B, C and D are not implemented or submitted by this workflow.

## What is compared

| Scenario | Pedigree animals n | Genotyped g | Markers m | Repetitions per method |
|---|---:|---:|---:|---:|
| A1 (already sent separately) | 20,000 | 10,000 | 50,000 | 5 |
| A2 | 50,000 | 10,000 | 50,000 | 5 |
| A3 | 100,000 | 10,000 | 50,000 | 5 |
| A4 | 250,000 | 10,000 | 50,000 | 5 |
| A5 | 500,000 | 10,000 | 50,000 | 5 |
| A6 | 750,000 | 10,000 | 50,000 | 5 |
| A7 | 1,000,000 | 10,000 | 50,000 | 5 |

Only existing cached full `cholesky` and `reduced` + cached Cholesky are used.
Both return PCA scores for all n animals. The two methods use the same data,
initial RNG state, rho=5, q=4, l=20, 50 trace vectors, PCA seed123, uncentered H,
genotype centering 0.5, epsilon0.01 and one thread. Five repetitions measure
timing variability on one population and seed, not five independent populations.

## Fixed genotype cohort and nested pedigree design

**Reuse the exact A1 input file; do not regenerate its markers.** A1 contains
20,000 animals in ten generations, with all 10,000 animals in the last five
generations genotyped. Preserve all original labels, parents, marker values and
marker ordering. The original file is read-only and its checksum is checked.

Append non-genotyped descendants, in cohorts of 20,000. The first new cohort
draws parents from the final A1 generation (2,000 animals). Each subsequent
cohort draws parents from the previous new cohort, using disjoint sire/dam
pools. One maximum pedigree is generated with extension seed200123, then each
scenario uses a prefix. Thus the same animal has exactly the same parents
wherever it appears. A2's 50,000 animals cut the second extension cohort partway
through; all its parents still precede their offspring. Later prefixes preserve
that partial cohort. The added cohorts number 2,4,12,24,37,49 for A2–A7;
the total pedigree depth grows from the original ten generations.

No genotypes are needed for added non-genotyped animals. Each scenario saves
only its pedigree, never another copy of the 500-million-entry genotype matrix.
This is a controlled **descendant-expansion** experiment. The genotyped cohort
becomes older as n grows; this is not a constant-depth ten-generation design
or a representative sample of every real population structure.

Adding descendants does not change relationships between existing animals,
so A[g,g] remains the same. The dependency closure for reduced Masuda is also
expected to remain the A1 closure (18,208 retained animals in the reported A1
pilot). Each fitted run checks that expectation; cached full retains n animals.
The complete H operator and randomized PCA still work on n rows. H changes in
dimension and includes the new animals. Do not compare raw PCA coordinates
across different n as if they were outputs for the same matrix.

## Organization and shared packages

The new bundle is `02_A_pedigree_g10k_m50k_20261117.tar.gz`. Inside:

```text
02_A_pedigree_g10k_m50k_20261117/
  RUN_ON_EDDIE.md
  validation/eddie_pedigree/       # one shared script set for all six scenarios
  source_versions.txt
  source_manifest.csv
  base_package_sources.csv
  study/
    data/                        # A1 path/checksum, library hashes, pedigree index
    experiments/
      02_A2_n50k_g10k_m50k_20261117/
      03_A3_n100k_g10k_m50k_20261117/
      04_A4_n250k_g10k_m50k_20261117/
      05_A5_n500k_g10k_m50k_20261117/
      06_A6_n750k_g10k_m50k_20261117/
      07_A7_n1m_g10k_m50k_20261117/
```

Each scenario contains `data/pedigree.rds` and
`runs/full/attempt1/g10000_rep1/` through `g10000_rep5/`. Per-method fit, RNG,
diagnostics, measurements and process logs are retained. Scenario summaries
`summary.csv`, `measurements.csv`, `comparison.html`, and `CASE_PASSED` live in
the enclosing `runs/full/attempt1/` folder.

All scenarios use **the existing A1 R-library/4.4 read-only**, not six new
installations. Preparation checks scientific source hashes against the frozen
A1 manifest, then records checksums of the actual installed package files;
workers verify those checksums and namespace paths. Do not delete, move or
update the A1 library, source bundle or genotype file while these runs depend
on them. The new archive contains scripts/anchors, no large data or binaries.

## Submission: one sequential chain

A1 full job **62242996** has already been submitted. It is not resubmitted.
If it is still active, the new preparation waits for it. If it is no longer
active, the submission wrapper requires all five original A1 COMPLETE markers.
Preparation always requires those markers, even after a scheduler hold expires.
This prevents failed A1 work from silently becoming accepted input.

The wrapper submits one preparation job, six five-task arrays, and six summary
jobs: **13 scheduler jobs**, covering **30 paired tasks = 60 new PCAs**.
Each array uses `-tc 1`. A separate summary waits for its WHOLE array and
requires all five successful pairs before writing CASE_PASSED. The next array
waits for that summary job AND checks its CASE_PASSED marker. Task completion
order within an array is not assumed. A failed earlier scenario causes later
checks to stop; later scenarios must not be reported as successfully tested.
Held jobs can still produce short failed gate jobs if dependencies failed;
scheduler holds themselves do not test successful exit status.

Run on the **Mac**:

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/02_A_pedigree_g10k_m50k_20261117.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

Then on **Eddie**, extract once into a new folder:

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
test ! -e 02_A_pedigree_g10k_m50k_20261117 && tar -xzf 02_A_pedigree_g10k_m50k_20261117.tar.gz
cd 02_A_pedigree_g10k_m50k_20261117
bash validation/eddie_pedigree/submit.sh all
qstat -u "$USER"
```

If the experiment directory already exists, do not extract over it. Inspect its
jobs and markers first. If submission says already submitted, do not remove the
submission marker. `submitted_all_attempt1/jobs.tsv` records every returned
job ID, scenario and resource request, including partial submissions. Inspect
that file if qsub rejects a later request. Repeated submission is deliberately
blocked to prevent duplicate expensive work.

The exact A1 root defaults to
`~/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116`.
Environment overrides PCA_BASE_ROOT and PCA_A1_JOB_ID are available for a
documented alternate location/job; they are not needed for Jaime's current run.

## Resources and failure handling

Each paired task requests one slot, 64G h_vmem, and 48 hours. The two methods
run sequentially, not in parallel. Summary jobs request 4G and one hour; the
preparation uses 64G and 48h. Queue availability is determined by Eddie and
requests can be rejected. No internal unlimited runtime is promised.

The observed A1 process peaks were about 19.15 GiB (full) and 15.39 GiB
(reduced). Those are not predictions for million-animal runs. Input size is
unchanged, but sketches, triangular solves, inbreeding calculation and sparse
factor fill-in can grow with n. Current getGx still processes the ordinary
genotype matrix in one block. No getGx or numerical algorithm is changed here.

Before each pair, save a planning allowance for genotype temporaries and n-by-l
work arrays; compare it to a default 56 GiB planning budget and Linux node
MemAvailable. The allowance is a heuristic, NOT a bound on sparse factorization
memory. Failure writes NOT_RUN_RESOURCE_LIMIT rather than an invented timing.
Actual OOM/time-limit failures remain failed measurements/logs; consult qacct.
If resources prove inadequate, preserve the attempt and diagnose before changing
requests. Never silently reduce n, m, g, iterations, accuracy or repetition count.
The source manifests reject editing the running scripts. Do not blindly rerun
all successful earlier scenarios to retry one failed larger case.

Useful commands from the new root:

```bash
cat submitted_all_attempt1/jobs.tsv
qstat -u "$USER"
find study/experiments -type f -name COMPLETE | wc -l
find study/experiments -type f -name CASE_PASSED
```

Thirty new COMPLETE markers and six CASE_PASSED markers are expected if all
scenarios succeed. A1 results remain in their original folder. Inspect failed
method logs and scheduler accounting instead of treating empty qstat as success.

## Accuracy and timing

Preparation checks every original pedigree prefix, the shared genotype checksum,
and original relationships in a small explicit dense extension fixture. No
dense large A or H is constructed. Per-scenario repetition1 checks Masuda/HX
products at relative Frobenius tolerance1e-10. Every pair checks eigenvalues,
aligned scores, principal angles, trace and explained proportions at1e-6.
All fits must retain n score rows and use one CHOLMOD factor. These are matched
agreement checks, not exact-eigenvalue accuracy claims for large randomized PCA.

PCA elapsed includes getLInv, solver preparation, trace estimation and randomized
PCA; loading/hash checks, serialization and separate validation are outside it.
Whole-process RSS and wall time are measured separately. Five-run medians and
IQRs, retained animals, internal dimension, solver preparation, factor count/class,
call count, versions, node and scheduler identifiers are saved. No profiling
instrumentation, new C++ code or new solver is added.

Entry points: submit.sh (user), prepare_job.sh/prepare.R (one preparation),
pair_job.sh (pair or summary mode), pair.R/fit.R (measurements), summarise.R
(success-gated report). common.R and extend.R are shared helpers. The builder is
`validation/make_eddie_pedigree_bundle.R`. Scientific package code is unchanged.

Local small tests use PCA_SMOKE_TEST=1, n=400/600/1000, g=100, m=80, with separate
smoke folders and the already validated small A1 library/data. They are not
Eddie scalability results. Do not set PCA_SMOKE_TEST in actual Eddie submissions.
