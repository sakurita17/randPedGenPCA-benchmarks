# Eddie A1 pilot: cached full and reduced Cholesky

**17 November correction:** the original November16 archive requested h_vmem.
Later accounting exposed an enforced h_rss limit in the pedigree extension.
Current source templates now request h_rss; frozen archives are unchanged.
Use [the recovery guide](eddie_rss_recovery.md) for existing failed work, not a
replacement of its frozen source. Resource descriptions below document the
original pilot bundle and must not be read as a current h_vmem recommendation.

## Scope and population

This is a new benchmark, separate from the November 7 fixed-100k study.
Only two existing solvers are tested: `cholesky` (full auxiliary system with
one cached CHOLMOD factor) and `reduced` (exact dependency reduction, then one
cached CHOLMOD factor). No scientific package source is changed. No original
repeated-solve baseline, PCG, new Li-based solver or C++ rewrite is included.

A1 has 20,000 animals in ten generations of 2,000, 10,000 genotyped animals
(all animals in the final five generations), and 50,000 independent synthetic
markers. These are synthetic markers, not actual WGS data. Parents are drawn
from disjoint sire/dam pools in the preceding generation. Founder allele
frequencies are drawn uniformly from 0.1 to 0.9; offspring receive one allele
from each parent by independent Mendelian segregation at each marker. Sex
pools are not stored as a phenotype. There is no linkage model.

The last two generations contain only 4,000 animals, so they cannot supply
10,000 genotyped individuals. The five-generation policy is explicit and
differs from the older study. This is a NEW population, not a recovery of old
1,000-marker data. Genotype simulation proceeds in blocks of 500 markers to
limit temporary generation matrices. The pedigree RNG uses seed 100123;
block b uses seed 100123+b. The final integer matrix is saved once as an
uncompressed RDS with a checksum and then reused unchanged by both methods.
Changing simulation block size changes the generated data and requires a new
bundle. This pilot does not yet establish the nested pedigrees/genotype
cohorts needed for later A/B/C/D scenarios.

Both methods use uncentered H, genotype centering 0.5, epsilon 0.01, rho=5,
q=4, l=20, 50 Hutch++ vectors, and PCA seed 123. All 20,000 PCA rows are kept.
The initial RNG state is saved and checked to agree across each paired run;
the existing direct methods do not draw additional solver randomness.

## What happens on Eddie

1. Preparation installs the frozen scientific sources in a private library,
   creates the single population and saves it. Existing libraries are untouched.
2. Small explicit checks use ONLY 200 animals, three probe seeds and three RHS
   columns, verifying both Masuda products and HX against dense references.
3. One pilot task runs the two full-sized PCAs sequentially in fresh R
   processes, with input checksum, PCA and direct-product checks.
4. You inspect pilot time/memory and run the pilot summary. Only then may you
   submit five additional paired tasks; these also run sequentially (`-tc 1`).
5. The full summary reports five-run medians and IQRs per method.

There are two pilot PCAs and ten measured full PCAs. The pilot is not silently
included in the five-run median. A phase/attempt cannot be submitted twice by
the wrapper. Failed outputs must be preserved; use an explicit new attempt
label after diagnosis rather than overwriting files.

## Resource plan and limitations

The 10,000 by 50,000 genotype matrix has 500 million entries: approximately
1.86 GiB as integers or 3.73 GiB as doubles, excluding names and attributes.
Centering, validation, subsetting and multiplication create temporaries.
The existing getGx path treats an ordinary matrix as one whole block;
`blockSize` alone does NOT bound its memory usage. This pilot intentionally
measures that unchanged implementation. It is not an out-of-core benchmark.

The initial request is one slot, h_vmem=64G, h_rt=48:00:00. These are requested
limits, not guaranteed availability or measured requirements. Sparse factor
fill-in depends on the pedigree. A planning allowance of 64 bytes per genotype
entry (~29.80 GiB here) is recorded and checked against the default planning
budget of 56 GiB. This is a conservative heuristic, not a proof of fit. Inspect
pilot RSS and qacct before proceeding. The scripts record Linux node memory
information and scheduler IDs. A rejected resource plan creates a
NOT_RUN_RESOURCE_LIMIT marker; an OOM or time-limit failure is not success.
Do not increase large-case concurrency before measuring memory and I/O needs.

All BLAS/OpenMP thread settings are one. Both methods in each pair share an
allocation, but different repetitions may run on different nodes. Method order
alternates across repetitions. Checksums and source manifests protect inputs;
do not edit frozen scripts to change settings. Use a new source bundle instead.

## Step 1: copy from the Mac

Run in the Mac terminal:

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/eddie_A1_n20k_g10k_m50k_20261116.tar.gz \
  s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

## Step 2: extract and submit ONLY the pilot on Eddie

Do not extract over an existing experiment folder.

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
test ! -e eddie_A1_n20k_g10k_m50k_20261116 && \
  tar -xzf eddie_A1_n20k_g10k_m50k_20261116.tar.gz
cd eddie_A1_n20k_g10k_m50k_20261116
bash validation/eddie_scalability/submit.sh pilot
qstat -u "$USER"
```

The wrapper submits a `pcaA1_prepare` job and a `pcaA1_pilot` array task held
until preparation exits. Scheduler holds alone do not prove preparation passed;
READY and VALIDATED markers are also required. If preparation fails, the pilot
must fail its gates. No full benchmark is submitted automatically.

Scripts use `source /etc/profile` before loading R/4.4 in noninteractive jobs.
Dependencies MASS, Matrix, Rcpp, spam and ggplot2 must already be available
through the R module or existing shared R library. Scientific package sources
are installed in this bundle's own R-library/4.4. The bundle contains source,
not compiled Mac binaries. Email end/abort notifications are requested for
s2745345@ed.ac.uk; mail is not a substitute for COMPLETE and exit-status checks.

## Step 3: monitor and summarise the pilot

```bash
qstat -u "$USER"
find study/runs/pilot -type f -name COMPLETE
ls -lh pcaA1_prepare.o* pcaA1_pilot.o*
```

Use `tail -n 30` with the actual log filename shown by ls. One pilot COMPLETE
is expected. Empty qstat alone does not establish success. If needed use
`qacct -j JOB_ID` with the actual numeric ID.

```bash
module load R/4.4
export R_LIBS_USER="$PWD/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
Rscript --vanilla validation/eddie_scalability/summarise.R pilot
```

Share this summary and peak RSS before deciding to submit all repetitions.

## Step 4: five paired repetitions AFTER reviewing the pilot

```bash
bash validation/eddie_scalability/submit.sh full
qstat -u "$USER"
```

There are five array tasks and a maximum of one running task. Each contains
both methods sequentially. Disconnecting SSH does not cancel submitted jobs.
If a retry is justified, preserve the failed attempt and use `full attempt2`;
the summary must use the same attempt label. A rejected qsub may also leave a
submission marker; inspect it before deciding whether any work was submitted.

When five COMPLETE markers exist:

```bash
find study/runs/full/attempt1 -type f -name COMPLETE | wc -l
Rscript --vanilla validation/eddie_scalability/summarise.R full
```

CSV and offline English HTML reports are under
`study/runs/full/attempt1/{summary.csv,measurements.csv,comparison.html}`.
To download the report folder from the Mac:

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
mkdir -p eddie_results/A1_20261116
scp -r s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116/study/runs/full/attempt1 \
  eddie_results/A1_20261116/
open eddie_results/A1_20261116/attempt1/comparison.html
```

## Timing, accuracy and traceability

PCA elapsed covers the entire rhpca(pedigree, M) call, including getLInv, one
Masuda preparation/factorization, Hutch++ and randomized PCA. Package/data
loading, input hashing, fit serialization and correctness checks are excluded.
OS process wall time and whole-process peak RSS are also saved, using
/usr/bin/time -v on Eddie (-l for the small Mac test). Solver preparation,
factor class/count, factor bytes, retained n, internal dimension, solve calls,
versions, node, scheduler IDs and RNG state are recorded per run. Simulation
and data serialization times are recorded once during preparation.

Per-function solve and getGx times are NOT separately instrumented in this
unprofiled pilot. A future profiling run is separate from benchmark timings.
No speedup or large-case feasibility is claimed before measured results exist.

PCA checks cover leading eigenvalues, Procrustes-aligned scores, maximum
principal angle, Hutch++ traces and explained proportions at tolerance 1e-6.
Pilot and full repetition 1 also check three-column implicit Masuda/HX products
against cached full at relative Frobenius tolerance 1e-10 (zero reference:
absolute tolerance 1e-12). Closure outside retained dependencies must be zero.
These are numerical agreement checks, not exact-eigenvalue validation of the
randomized approximation. Dense explicit references exist only in the small
fixture. Both measured runs must use one CHOLMOD factor and retain all PCA IDs.

Source files:

| File | Role |
|---|---|
| validation/make_eddie_a1_bundle.R | Freeze source, checksums, Git versions and guide; make archive |
| validation/eddie_scalability/common.R | Fixed configuration and integrity gates |
| validation/eddie_scalability/simulate.R | New pedigree and blocked genotype simulation |
| validation/eddie_scalability/prepare.R | Isolated installation and one-time data preparation |
| validation/eddie_scalability/validate.R | Small explicit operator reference checks |
| validation/eddie_scalability/fit.R | One fresh unprofiled PCA process |
| validation/eddie_scalability/pair.R | Sequential pair, OS memory and numerical checks |
| validation/eddie_scalability/summarise.R | Successful-run tables and report |
| validation/eddie_scalability/prepare_job.sh | Scheduler preparation job |
| validation/eddie_scalability/pair_job.sh | Scheduler paired PCA task |
| validation/eddie_scalability/submit.sh | Submission wrapper and duplicate guards |

The small local infrastructure test uses PCA_SMOKE_TEST=1, creates separate
`smoke/` data/results, and is labelled 200 animals, 100 genotyped and 80 markers.
Its five paired repetitions verify the machinery; they are not A1 results.
