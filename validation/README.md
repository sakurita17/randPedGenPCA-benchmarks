# Current scripts

## RSS-limit recovery (17 November 2026)

`eddie_recovery/submit.sh` preflights the frozen original series, preserves
incomplete output and submits only missing pairs with explicit h_rss=64G.
It reuses the ORIGINAL numerical workers/library and adds no new population.
Builder: `make_eddie_recovery_bundle.R`; guide:
[eddie_rss_recovery.md](../docs/eddie_rss_recovery.md). Local A1/pedigree shell
templates now use h_rss for future bundles; already frozen archives are not
edited. Do not re-extract new templates over an existing Eddie study.

## Pedigree expansion A2–A7 (prepared 17 November 2026)

`eddie_pedigree/submit.sh all` is the only new user submission entry point.
It waits for the existing A1 full job, reuses its genotype file and installed
library, then queues six serial five-pair scenarios with success-gated summaries.
`make_eddie_pedigree_bundle.R` freezes this infrastructure. Read
[the pedigree-series guide](../docs/eddie_pedigree_series.md) for the descendant
extension design, folder names, resources and transfer commands. No new
scientific solver or package installation is introduced.

## Active A1 pilot (16 November 2026)

Start with [the experiment index](../docs/EXPERIMENT_INDEX.md) to distinguish
current and historical studies. Current entry point:
`bash validation/eddie_scalability/submit.sh pilot` (already submitted on Eddie;
do not resubmit). Jobs: preparation 62219942, pilot array 62219943. This is the
new 20k pedigree / 10k genotyped / 50k marker study, with cached full and reduced
Cholesky only. See [the A1 guide](../docs/eddie_A1_pilot.md) for the script-role
table, checks, outputs, pilot gate and five-repetition phase. The older
`eddie_100k/` folder belongs to the completed 100k / 1k-marker study.

## Large benchmark

- `run_large_population.py`: existing experiment coordinator; the PCA is calculated in R.
- `large_population.R`: shared R worker for simulation, PCA and implicit diagnostics.

## Follow-up experiments

- `run_followups.py`: coordinates small exact-reference validation or nested genotyping experiments.
- `followup_worker.R`: exact reference, exact comparisons and fixed-pedigree subset generation.
- `followup_job.sh`: Eddie batch wrapper for those two experiments.

## Local profiling: profvis

- `profile_profvis.R`: profiles one saved dataset in R; saves raw Rprof measurements, a native profvis widget, PCA fit and a self-contained native HTML report.
- `profvis_utils.R`: checks dependency source references and locates Pandoc for HTML export.
- `view_profvis.R`: opens or rebuilds a saved native report without rerunning PCA.

Read [the local profvis guide](../docs/profiling_profvis.md) before running.
Ordinary profiling follows the single reduced-plus-cached-Cholesky production
default, independent of the input size. Solver alternatives are explicit study
references; see [the production guide](../docs/production_solver.md).
The old lineprof driver, custom viewer, custom reports and Eddie wrapper are
preserved in `archive/profiling_lineprof_20261104/`, with their original hashes.
The earlier `profile_pca.R`/`profile_job.sh` alternative remains in
`archive/cleanup_20261102/`. Neither historical workflow is an active entry point.

## Before/after factorization measurements

- `run_factorization_comparison.R`: prepares isolated frozen-reference/candidate
  libraries and runs an unprofiled comparison using saved input data.
- `compare_pca_versions.R`: alternates fresh reference/candidate R processes,
  checks numerical agreement, and records median time and peak process RSS.
- `measure_pca.R`: internal one-PCA measurement worker.

See [OPT-001](../docs/optimization_OPT001.md) for versions, tests and commands.

## Solver strategy experiments (OPT-002)

- `compare_masuda_solvers.R`: compares cached Cholesky, matrix-free PCG and exact
  dependency reduction with rotating order and fresh single-threaded R processes.
- `solver_experiment_worker.R`: one PCA; saves fits, convergence diagnostics,
  source snapshots and explicit failure status. No silent PCG fallback.
- `render_solver_report.R`: offline English comparison HTML from measured CSVs.
- `audit_solver_backends.R`: audits factor classes and reuse from the saved timed
  runs, distinguishing CHOLMOD from a possible LU fallback without retiming them.

See [OPT-002](../docs/optimization_OPT002.md) for algorithms, tolerances, versions,
the incremental ancestor-queue improvement and reproduction commands.

## Results and reports

- `eddie_100k/`: population preparation, paired array tasks, direct operator/PCA
  verification, summaries and guarded pilot/full job submission. Fixed n=100,000,
  nested genotyping up to 60%; one source bundle with isolated package installation.
  `recover_legacy.R` replays the original RNG sequence and rejects any difference
  from the saved pedigree or original genotypes before accepting additional rows.
- `make_eddie_100k_bundle.R`: freezes scientific R/C sources and study scripts
  for transfer to Eddie; compiled Mac libraries and old outputs are excluded.

- `run_factorization_comparison.R`: original versus cached PCA in isolated
  libraries; `frozen_opt001` selects the first cache-only version, without reduction.
- `render_factorization_report.R`: total-runtime comparison with output accuracy
  and full-pedigree ID checks; keeps factor reuse separate from dependency reduction.

- `verify_reduced_operators.R`: direct inverse-genotyped, H and centered H product
  checks against frozen full-system sources and independent small dense matrices.
  Uses a new output folder; does not change production code or timing results.
- `render_operator_verification.R`: creates an offline English verification report.

See [operator equivalence](../docs/reduction_equivalence.md) for the proof,
predeclared tolerances, tested inputs and limits on paper novelty claims.

- `summarise_eddie.py`: merges and audits downloaded CSVs into comparison tables.
- `export_eddie_tables.R`: exports Excel and figures; defaults to English.
- `render_eddie_report.py`: renders the offline HTML summary; defaults to English.

Older validation/report pipelines were archived together, with a supporting copy
of their R helpers. They are no longer mixed with these active scripts.
