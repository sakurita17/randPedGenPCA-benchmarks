# randPedGenPCA benchmarks

## Start here

For the **Monday 23 November meeting**, open
[the meeting pack](reports/meeting_20261123/START_HERE.html): research report,
ten-slide presentation, presenter notes, figure, data and pending-evidence steps.

Approved large-size continuation: `validation/eddie_reduced/README.md`, only
reduced + cached Cholesky at250k–1m, preserving earlier comparisons and the
censored full-method factorization evidence. Do not restart the old full chain.

For **which experiment is which**, the active A1 jobs, script roles, data and
result locations, start with **[the experiment index](docs/EXPERIMENT_INDEX.md)**.

**Current recovery:** [correct the resident-memory request](docs/eddie_rss_recovery.md)
after A3 repetition5 was killed by h_rss. Preserve A2 and A3 repetitions1–4;
retry only missing pairs with explicit h_rss. Do not resubmit the original series.

Next: [Experiment A pedigree expansion, A2–A7](docs/eddie_pedigree_series.md),
50k–1m animals with the same A1 genotypes and shared package library. Its
separate bundle queues six five-pair scenarios in sequence; A1 is not resubmitted.

For session recovery, active Eddie job IDs, Git/source versions, script names
and the next comparison to perform, read **[the session handoff](docs/SESSION_HANDOFF.md)**.

Open **[the English results summary](reports/eddie_comparison/summary_en.html)**
in a browser, or **[the comparison workbook](reports/eddie_comparison/comparison_tables_en.xlsx)**
in Excel. These are local files; no website or server is required.

## Current workflows

The [production implementation](docs/production_solver.md) uses one default
route for all inputs: exact dependency reduction and a cached Cholesky solve
shared by Hutch++ and PCA. No per-dataset solver choice is required.

| Task | Entry point | Instructions |
|---|---|---|
| Original R simulation/scalability benchmark | `R/run_scalability_benchmark.R` | [R benchmark guide](R/README_scalability_benchmark.md) |
| Large-population experiment used on Eddie | `validation/run_large_population.py` | [Large-population guide](docs/large_population_exercise.md) |
| Exact-reference and fixed-pedigree genotyping experiments | `validation/run_followups.py` | [Follow-up guide](docs/followup_experiments.md) |
| Local profiling and native interactive HTML reports | `validation/profile_profvis.R` and `validation/view_profvis.R` | [Local profvis guide](docs/profiling_profvis.md) |

The scientific computations are in R. The Python launchers used for completed
experiments are retained to reproduce those experiments. The current profvis
profiling workflow runs directly in R on the Mac. For separate computations
on Eddie, submit jobs through `qsub` rather than using a login node.

## Folder map

- `R/`: original R benchmark, its dependencies and population generators.
- `validation/`: current experiment, profiling and report scripts. See its [file index](validation/README.md).
- `docs/`: guides for the active workflows.
- `tests/`: numerical smoke checks for the benchmark and follow-up datasets.
- `eddie_results/`: unmodified CSVs/configurations downloaded from Eddie.
- `reports/eddie_comparison/`: English HTML summary and Excel workbook; technical tables in `data/`, figures in `figures/`.
- `archive/cleanup_20261102/`: previous local outputs, older validation workflows, alternative profiler and Spanish reports. Files were archived, not deleted.
- `archive/profiling_lineprof_20261104/`: superseded lineprof scripts, custom viewers/reports and guide, preserved with a SHA-256 manifest.

New experiment results are created in `output/` when an experiment is launched.
Previous local results were moved to `archive/cleanup_20261102/output/`.
The cleanup did not change any files on Eddie or the neighbouring scientific packages.

## Update the English summary locally

From this repository root, after downloading the latest Eddie CSVs:

```sh
python3 validation/summarise_eddie.py
Rscript validation/export_eddie_tables.R
python3 validation/render_eddie_report.py
```

The report defaults to English. Spanish/bilingual text can be generated with
`summarise_eddie.py --language es` or `--language both`; the R exporter accepts
`reports/eddie_comparison es`, and the HTML renderer accepts `--language es`.

For profiling, read [the profvis guide](docs/profiling_profvis.md). It explains
source-reference preparation, the two local runs and how to open/share each
native `profile.html`. Old lineprof results remain historical records in
`output/profile_local_20261103/`; new results use `output/profvis_local_20261104/`.

The [Hutch++ trace algorithm guide](docs/hutch_trace_algorithm.md) explains the
estimator, its vector budget and its connection to PCA.

The [algorithm alignment note](docs/algorithm_alignment.md) maps the specified
randomised-PCA steps to the implementation and documents the benchmark-only
correction to eigenvalue-scaled score comparisons.

For the reference-version, correctness and before/after measurement workflow,
read [the optimization protocol](docs/optimization_protocol.md). The initial
[change log](reports/optimization/change_log.csv) records historical reference
measurements. Frozen code commit IDs are recorded in
`reports/optimization/baseline_versions.json`.

[OPT-001](docs/optimization_OPT001.md) reuses the non-genotyped A-inverse block
factorization across Hutch++ and PCA. Small correctness/performance checks are
recorded separately; the original uncached-versus-cached target-size comparison
remains separate from the three-strategy study below.

[OPT-002](docs/optimization_OPT002.md) adds matrix-free PCG and exact pedigree
dependency reduction alongside cached Cholesky. It records comparisons on the
saved 500/4,000-genotyped cases, accuracy, peak RSS and native profvis component
reviews. The English table report is `reports/optimization/OPT002/comparison.html`.

[Direct operator verification](docs/reduction_equivalence.md) checks the reduced
genotyped inverse product, full H products and centered H products against frozen
references and independent small dense examples. It includes the block-factor
proof, predeclared numerical tolerances and prior-literature limitations.
The English report is `reports/validation/reduced_operators/summary.html`.

The [Masuda code walkthrough](docs/masuda_code_walkthrough.md) compares the
original function, factorization reuse and exact auxiliary reduction, with an
annotated shared function body and explicit input/output dimensions.

The [Eddie 100,000-animal study](docs/eddie_100k_60percent.md) prepares nested
genotyping from 0.5% to 60%, paired cached-full/reduced runs, pilot gates and
English reports. It reuses the existing saved pedigree and its 10% genotype
cohort, recovering unretained marker states through verified original RNG replay.
The frozen transfer bundle is built with
`validation/make_eddie_100k_bundle.R`; computation and job orchestration use R
and Bash, with no Python runtime dependency.

The [new A1 scalability pilot](docs/eddie_A1_pilot.md) compares only cached full
and reduced Cholesky on a new 20,000-animal pedigree with 10,000 genotyped animals
and 50,000 markers. A one-pair resource pilot precedes five sequential paired
repetitions. Build its separate source-only bundle with
`validation/make_eddie_a1_bundle.R`; no older Eddie results are overwritten.
