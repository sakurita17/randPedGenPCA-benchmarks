# A/B/C cattle full-analysis benchmark

This workflow runs independent analyses against the scenario packages under
`study/abc_inputs/attempt1/`. Each replicate rereads its inputs, constructs the
pedigree object, recomputes `Li`, prepares the reduced Masuda solver with one
CHOLMOD factorization, estimates trace with Hutch++ (50 vectors), and runs
randomized PCA (`rho=5`, `q=4`, `l=20`). No `Li`, solver, or genotype calculation
is loaded from an earlier replicate.

`run_one.R` uses `system.time()` for each stage and records elapsed, user CPU,
and system CPU seconds. It also records per-stage best-effort `/proc/self/io`
deltas and `/proc/self/status` snapshots (`VmRSS`, `VmHWM`, `VmPeak`). The job
is wrapped in `/usr/bin/time -v` for process peak RSS; Grid Engine `qacct`
provides a second job-level RSS record. BEDMatrix maps the BED: opening time is
separate from genotype access during Hutch++, PCA, and diagnostic products.

The stages include input and BED opening, pedigree-object construction,
`getLInv()`, `inputHx()`, reduced solver setup, Hutch++, PCA, diagnostic
`getGx()` and `getHx()` probes, and result saving. Diagnostic probes run after
PCA so they do not prewarm the BED before the main analysis. The reported core
end-to-end time sums loading through PCA and excludes diagnostic probes and
result serialization. Whole-process wall time and peak RSS are also preserved.

## Pilot order

First install the frozen package sources into a dedicated Eddie R library. The
install command accepts an attempt label; use a new label when retrying a
failed installation:

```bash
bash validation/eddie_abc_benchmark/submit.sh install attempt3
qstat -u "$USER"
```

Wait for the install job to finish. Check its `qacct`, the files under
`installation_logs/attempt3_JOBID/`, and
`study/abc_benchmarks/INSTALL_PASSED` before submitting a pilot. The install
script removes `._*` AppleDouble metadata sidecars from package source folders
before compilation; these are not R or C++ source files.

Run one representative case from each series, one at a time. The first A
pilot reached PCA but failed in the post-PCA `getHx` diagnostic because its
probe had only the genotyped-animal rows. The diagnostic now uses one row per
pedigree animal; preserve that failed output and retry under `attempt2`:

```bash
bash validation/eddie_abc_benchmark/submit.sh pilot A attempt2
bash validation/eddie_abc_benchmark/submit.sh pilot B attempt2
bash validation/eddie_abc_benchmark/submit.sh pilot C attempt2
```

Pilots: A = 200k pedigree, 10k genotyped, 50k SNP; B = 1.2m pedigree, 500
genotyped, 50k SNP; C = 1.2m pedigree, 10k genotyped, 50k SNP. B and C each
rebuild the 1.2m-animal pedigree solver in their independent process. Inspect
`qacct`, the job log and its `COMPLETE` marker before submitting the next pilot.
Pilots establish execution/resource feasibility; they are not final replicated
results.

After pilots pass, submit individual full replicates:

```bash
bash validation/eddie_abc_benchmark/submit.sh full A_n200000_g10000_m50000 1
```

Full scenario names are the 25 folders under `study/abc_inputs/attempt1/`;
replicate numbers are 1–5. An optional attempt label can be supplied after the
family for pilot or after the replicate for full, for example `pilot A attempt2`
or `full A_n200000_g10000_m50000 1 attempt2`. Results go under
`study/abc_benchmarks/{pilot,full}/ATTEMPT/`. A submission guard prevents
accidental overwriting; a new attempt preserves earlier outputs.

After a set of runs has completed, aggregate its per-run summaries and stage
records:

```bash
Rscript validation/eddie_abc_benchmark/summarise.R pilot attempt1
Rscript validation/eddie_abc_benchmark/summarise.R full attempt1
```

The `full/summary.csv` output gives medians and quartiles by scenario, including
input-loading, `getLInv`, solver setup, Hutch++, PCA, diagnostic products, and
process peak RSS. The raw per-replicate stages remain in each run directory and
in `all_stage_timings.csv`.

## Revised redesign and all-genotyped case

The current 10-setting design uses the standalone inputs under
`study/abc_inputs/redesign_attempt2/`; submit runs with
`validation/eddie_abc_benchmark/submit_redesign.sh`. Replicates are numbered
1–10 and results are stored in `study/abc_benchmarks/full/redesign1/`.

For the B100 setting, every pedigree animal is genotyped. The reduced Masuda
auxiliary system then has dimension zero, so the correct CHOLMOD factorization
count is zero. The earlier run wrapper incorrectly required exactly one and
returned exit status 1 after PCA, diagnostics, and result saving had completed.
The revised `run_one.R` checks the factorization count against the auxiliary
system dimension. The saved B100 replicate 1 can be finalized without rerunning
PCA with:

```bash
qsub -cwd -N abc_b100_recover -o logs -j y \
  -l h_rss=4G,h_vmem=4G,h_rt=00:30:00 \
  validation/eddie_abc_benchmark/recover_full_genotyped_run.sh
```

This recovery checks the saved score dimensions, animal order, finite values,
and required stage records before writing `summary.csv` and `COMPLETE`. The
original `.stderr` and `.time` files remain, and the recovery note records that
the original process exit was 1 because of the incorrect post-run assertion.
