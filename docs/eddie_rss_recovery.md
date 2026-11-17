# Recover experiment A after the h_rss failure

Prepared 17 November 2026. This overlay corrects scheduler resource requests;
it changes no scientific algorithm, genotype, pedigree or installed package.

## Confirmed failure and accepted evidence

Jaime pasted accounting for original array62244391, task5, scenarioA3:
hard_resources and granted_req included h_vmem=64G and h_rt=48h, but not an
explicit h_rss request; failed47: execd enforced h_rss limit; exit137;
maxrss16.293G. This establishes a resident-memory-limit failure, not exhaustion
of a correctly requested 64G resident allocation. The exact RSS limit that
was imposed is not inferred from the sampled peak. The old request was wrong
for the current memory allocation policy and must not be reused for retries.

A2 has CASE_PASSED. A3 repetitions1,2,3,4 have COMPLETE; repetition5 does not.
No A4–A7 CASE_PASSED markers were reported. Their old predecessor gates prevent
scientific execution after A3 failed. The recovery independently scans markers
and checks successful measurements rather than assuming every old task failed.

## What the overlay does

1. Refuse recovery while any original series job remains active. Do not race
   output or delete/release old jobs automatically.
2. Verify the original frozen source manifest, input checksums and installed
   library hashes. Require all five A2 pairs to be valid.
3. Validate COMPLETE markers against paired measurements, numerical checks,
   configuration and retained score rows. Record every accepted file hash.
4. Plan to reuse every accepted pair and rerun only incomplete pairs. In the
   reported state this is A3 rep5 and A4–A7 rep1–5:21 new pairs /42 PCAs.
5. Move existing incomplete task directories into this overlay's failed/ tree,
   preserving bytes and recording paths/checksums. Root-level original job logs
   are untouched. Accepted pair directories are untouched.
6. Run the ORIGINAL frozen pair_job.sh/fit.R workers from the original series
   directory, adding **h_rss=64G** explicitly through qsub. Pair order, data,
   numerical parameters and random seeds are unchanged. Each retry reruns BOTH
   methods on one allocation, even if an incomplete pair saved one method.
7. Rebuild original scenario summaries from five successful pairs. Wait for
   each whole-array summary before the next scenario. Existing worker gates
   still require previous CASE_PASSED. A2 is never rerun.

The overlay deliberately restores the missing canonical attempt1 paths after
archiving incomplete attempts. This is a documented recovery, not overwriting
failed evidence or pretending all five pairs are new. New job IDs in the saved
measurement rows and record/jobs.tsv distinguish retries. Failure archives and
accepted-file hashes preserve the original attempt. Do not manually create
COMPLETE or CASE_PASSED, copy good results over missing repetitions, or edit
the original frozen manifest to bypass verification.

## Memory requests

Retry jobs explicitly request h_rss=64G, h_rt=48h, one slot and one thread.
Summary jobs request h_rss=4G and h_rt=1h. The old frozen script may still add
h_vmem=64G through its header; that header is preserved for source identity.
The NEW explicit RSS request is the relevant correction. It is not a claim
that every million-animal sparse factor fits in64G.

PCA_JOB_MEMORY (integer G, default64G) and PCA_JOB_TIME are optional overrides.
The preflight memory planning budget exported to old workers is7/8 of the
resident request, default56GiB. Actual Linux/node limits and granted resources
must be checked after submission. The script saves qstat requests for retries
when available. Use qacct for actual usage/failure after each finished job.
Do not change scientific settings to make failed scenarios fit silently.

Reference for the current h_rss policy: the ECDF-hosted Eddie guide at
https://git.ecdf.ed.ac.uk/mharvey2/eddie-for-agents/-/blob/main/README.md
describes the September2025 switch from h_vmem allocation to h_rss. The
University wiki may require authentication; the job's own accounting above is
the direct evidence for this specific failure.

## Transfer from the Mac

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/03_A_recovery_h_rss_20261117.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

## Run once on Eddie

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
test ! -e 03_A_recovery_h_rss_20261117 && tar -xzf 03_A_recovery_h_rss_20261117.tar.gz
cd 03_A_recovery_h_rss_20261117
bash validation/eddie_recovery/submit.sh
qstat -u "$USER"
```

This sends all missing work, sequentially. The default original root is
02_A_pedigree_g10k_m50k_20261117 alongside this overlay. It is reusable via
PCA_ORIGINAL_ROOT for a documented alternate path. No new input preparation,
genotype simulation or package installation is submitted.

If original jobs remain active, wait until they exit before invoking recovery
again. If record/ already exists, do not rerun or remove it: inspect its plan,
archive inventory and job IDs to avoid duplicates or losing a partial submission.
A qsub rejection can leave archived failure evidence and a partial jobs.tsv;
preserve both and diagnose before sending anything else.

## Where the evidence and results live

| Overlay file | Purpose |
|---|---|
| record/plan.csv | Per-scenario/repetition REUSE_PASSED versus RETRY_PAIR |
| record/jobs_plan.tsv | Missing task ranges; successful pairs are not submitted |
| record/accepted_files_before.csv | Hashes of accepted old outputs |
| record/archived_failed_files.csv | Original paths, archived paths and hashes |
| record/jobs.tsv | Actual recovery job IDs, scenario, tasks, RSS/time requests |
| record/job_JOBID_request.txt | qstat resource declaration for a submitted retry |
| failed/ | Preserved incomplete original task directories |
| source_versions.txt, source_manifest.csv | Version/hash identity of the overlay |
| original_manifest.csv | Required identity of original frozen scientific workers |

Final measurements/reports remain in the ORIGINAL experiment directories:
study/experiments/SCENARIO/runs/full/attempt1/. Root job logs from new submissions
are named pedR_nN.oJOB.TASK and pedR_checkN.oJOB, also in the original root.
The recovery's own record/ directory is never treated as a new population.

Report that A3 combines four successful original runs with one recovered run
using the corrected memory request. Same scientific code/input does not imply
same node or scheduler allocation; keep those differences visible when reporting
timing variability. All medians are over the five accepted paired runs only.
