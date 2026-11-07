# Eddie: fixed 100,000-animal pedigree, nested genotyping up to 60%

## Study design

Reuse the existing simulated pedigree with 100,000 animals in ten generations
of 10,000 and its 10,000 saved genotyped animals. The final six generations
supply the 60,000 eligible animals. There are 1,000 markers.
A fixed, original-cohort-first permutation produces nested subsets with
500, 1,000, 2,000, 4,000, 10,000, 20,000, 40,000 and 60,000 animals: respectively
0.5%, 1%, 2%, 4%, 10%, 20%, 40% and 60% of the whole pedigree.
Shared animals keep identical marker values; every scenario keeps the original
saved pedigree. Subsets through 10% come from the original cohort; the 10%
dataset exactly matches its genotype matrix and IDs. Larger subsets contain
the entire original cohort plus additional animals from the recovered pool.
Sampling is not uniform across all six generations at every fraction.

## Recovering information that was not saved

The two original Eddie files were reported to have identical pedigrees and
genotypes: 10,000 genotyped animals, 1,000 markers, ten generations, the last
two eligible generations and seed 100123. The default source is
benchmarks/output/large_20261031_173026_760549/data_100000.rds.

Changing a percentage does not supply the missing 50,000 marker rows. Recovery
re-executes the original simulation's RNG sequence, preserving the original
sampling calls. It stores additional already-generated marker states for the
last six generations without drawing extra random numbers. It checks the
regenerated pedigree and saved genotype matrix/IDs with identical(), then keeps
the ACTUAL saved pedigree object. Any mismatch stops preparation. The original
file is never overwritten; its checksum is checked before and after recovery.

This repeats the original simulation computation; it does not avoid all
simulation work. It recovers unretained states, with preservation accepted only
after exact checks pass. If generator/RNG versions differ, preparation must stop
for investigation. Without recovery or another genotype source, the saved
10,000-genotype cohort supports percentages only through 10% of this pedigree.

Compare exactly two routes: `cholesky` (cached full auxiliary system) and
`reduced` (exact dependency reduction plus cached CHOLMOD factor).
Both return PCA for all 100,000 original individuals. No repeated-original
solve, PCG, APY or dense exact H eigendecomposition is included.

The eligible pool is broader than in the older experiment, but its saved 10%
cohort is explicitly preserved as the direct input baseline. Other percentages
change H. Old code timings are not matched timing baselines for the new solvers.
The current simulator generates Mendelian segregation of independent markers
through the pedigree; this controlled benchmark is not a calibrated real genome.

Settings: uncentered H, genotype centering 0.5, epsilon 0.01, rho=5, q=4, l=20,
50 Hutch++ trace vectors, simulation seed 100123, subset seed 123 and PCA seed
123. Three full repetitions measure runtime variation, not different populations
or independent PCA seeds. Both strategies in each pair run sequentially on the
same allocated node, in fresh one-thread R processes. Order alternates by repetition.

## Copy the frozen bundle from the Mac

The prepared archive includes R source for both scientific packages and all
study scripts. It does not include compiled Mac libraries or old results.

```sh
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/eddie_n100k_g60_reuse_20261107.tar.gz \
  s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

## Extract and submit the pilot on Eddie

```sh
cd ~/HighlanderLab/jortiz/pca-benchmark
tar -xzf eddie_n100k_g60_reuse_20261107.tar.gz
cd eddie_n100k_g60_reuse_20261107
bash validation/eddie_100k/submit.sh pilot
qstat -u "$USER"
```

This submits a preparation job and two pilot array tasks held until that job
finishes. Task 1 pairs both strategies at 500 genotyped; task 2 pairs them at
60,000. Each task must also see the data READY marker; a failed preparation
cannot silently become a successful pilot. Pilot concurrency is one task.

Preparation installs the frozen scientific packages in this experiment's own
`R-library/4.4`, using existing dependencies from the R module and the existing
shared user library. It does not replace the older package installations.
If MASS, Matrix, Rcpp, spam or ggplot2 is missing, preparation stops and names it.
It loads the saved population, recovers unretained states with exact replay
checks, saves nested subsets and IDs, and records original-file checksums and
recovery provenance. Set PCA_EXISTING_DATASET when calling submit.sh to use
the other confirmed-identical source; it is exported to the preparation job.

Default requests are one slot, h_vmem=32G and h_rt=48:00:00 per job. These are
initial requests, not a guarantee of fit or the current maximum of every queue.
There is no internal computation timeout; the scheduler's wall-time and memory
limits still apply. A lost SSH connection does not cancel submitted jobs.
Notifications request end/abort email to s2745345@ed.ac.uk. Scheduler abort
notifications do not replace checking the saved results and exit status.

View preparation and pilot logs in the bundle root:

```sh
ls -lh pca100_prepare.o* pca100_pilot.o*
tail -n 30 pca100_prepare.oJOB_ID
tail -n 30 pca100_pilot.oARRAY_JOB_ID.1
qacct -j JOB_ID
```

Replace JOB_ID/ARRAY_JOB_ID by the submitted numbers; array log naming can vary
with scheduler configuration. Detailed method logs also exist below study/runs/.

## Check the pilots before starting the complete study

When both pilot tasks have finished:

```sh
module load R/4.4
export R_LIBS_USER="$PWD/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
Rscript --vanilla validation/eddie_100k/summarise.R pilot
```

The command requires both pilot COMPLETE markers, valid paired PCA comparisons,
successful direct Masuda/HX checks, all original output rows and one CHOLMOD
factor per measured PCA. It prints a table and creates study/PILOT_READY only
after those checks. Inspect actual time and peak RSS before choosing resources
for the full run. Successful jobs close to requested limits merit larger requests.

## Submit the complete comparison

```sh
bash validation/eddie_100k/submit.sh full
qstat -u "$USER"
```

This submits 24 array tasks: eight genotype counts times three repetitions.
Each task runs both methods, so there are 48 measured PCAs, in addition to the
four pilot PCAs. Full concurrency is two tasks. The script refuses submission
until the pilots have passed. It does not send the full study automatically.

To request different resources without editing frozen source files:

```sh
PCA_JOB_MEMORY=64G bash validation/eddie_100k/submit.sh full
```

Use a value supported by your allocation/queues. The final measurements record
hostname and job IDs; consult qacct for granted resources. Source checks reject
edits to the frozen scripts. A different numerical configuration should get a
new source bundle rather than silently replacing the original experiment.

## Results

After all 24 tasks finish:

```sh
Rscript --vanilla validation/eddie_100k/summarise.R full
```

The table, aggregate measurements and offline English HTML are saved in:

```text
study/runs/pilot/attempt1/summary.csv
study/runs/pilot/attempt1/comparison.html
study/runs/full/attempt1/summary.csv
study/runs/full/attempt1/comparison.html
```

Download the full report folder to the Mac using scp -r, then open comparison.html.
Per-method fit.rds, measurements, solver diagnostics, R session, logs and direct
operator probes remain on Eddie. PCA timing includes factor construction,
trace estimation and the complete PCA call. Loading data/package namespaces, serialization and
separate correctness checks are excluded; OS process wall time and peak RSS
are recorded separately. Object sizes are not substituted for peak RSS.

PCA comparisons check eigenvalues, aligned scores, subspace, trace and variance
proportions at tolerance 1e-6. One three-column random direct probe per genotype
count checks inverse(Agg)X and full HX at relative Frobenius tolerance 1e-10;
zero-reference absolute tolerance is 1e-12. These probes validate the tested
operator inputs; they are not a universal proof. No dense A or H is constructed.
Factor class, factor count, retained n and internal system dimension are saved.

Changing the genotype subset changes H itself. Differences between genotype
percentages are not approximation errors. Accuracy comparisons pair the two
strategies on the same input. The broader algebraic proof and previous direct
checks are recorded in docs/reduction_equivalence.md in the benchmark repository.

## Failed jobs and retries

Do not overwrite a failed task's logs. Inspect qacct and method logs first.
Existing task paths are protected. An explicit new attempt label preserves the
previous attempt:

```sh
PCA_JOB_MEMORY=64G bash validation/eddie_100k/submit.sh pilot attempt2
Rscript --vanilla validation/eddie_100k/summarise.R pilot attempt2
```

This reuses successfully prepared immutable data and reruns both pilot pairs.
If population preparation itself failed, preserve the incomplete bundle and
extract a fresh copy under a new directory for the next preparation. For a full
retry use `submit.sh full attempt2` and `summarise.R full attempt2`. Aggregate
reports require every task of that attempt, not a mixture of successful rows
from different attempts. Completed fits remain available if another task fails;
the pipeline does not claim that an interrupted factorization can resume.

## Rebuild and local verification

From the benchmark repository on the Mac:

```sh
Rscript validation/make_eddie_100k_bundle.R NEW_BUNDLE_NAME
```

Bundle source_versions.txt records Git HEADs and working status; source_manifest.csv
identifies actual frozen files. The study refuses changed source hashes.
PCA_SMOKE_TEST=1 selects a separate 400-animal, 40-marker workflow under smoke/;
it cannot be mistaken for the production n=100,000 data directory. Only this
local smoke mode allows prepare.R --skip-install with already installed packages.
Only this test mode creates a small legacy-format fixture to test recovery.
No small-test data are shipped in the transfer archive.
