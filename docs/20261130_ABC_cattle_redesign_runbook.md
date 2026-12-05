# Cattle A/B/C benchmark runbook

## Population

The base population is simulated with AlphaSimR. It contains one A/B/AB
population, 1,000 founders, 29 autosomes, 1,200,000 pedigree animals and a
5,000,000-SNP master panel. The saved simulation parameters define the founder
genomes, cohort schedule, traits and marker panels. See the comments in
`R/01_cattle_parameters.R` for the parameter values.

Scripts `R/02_simulate_cattle_founders.R` and
`R/03_simulate_cattle_population.R` generate the founder and population files.
The outputs include the pedigree, individual metadata, genotyped IDs and PLINK
genotypes. These files are large and are intentionally excluded from this
repository.

## Scenario design

All A, B and C settings use the same 100,000-animal pedigree core.

| Setting | Pedigree | Genotyped | SNPs | Quantity varied |
|---|---:|---:|---:|---|
| Shared baseline | 100,000 | 10,000 | 50,000 | Reference for all series |
| A2 | 200,000 | 10,000 | 50,000 | Pedigree size |
| A3 | 500,000 | 10,000 | 50,000 | Pedigree size |
| A4 | 1,000,000 | 10,000 | 50,000 | Pedigree size |
| B2 | 100,000 | 25,000 | 50,000 | Genotyped animals |
| B3 | 100,000 | 50,000 | 50,000 | Genotyped animals |
| B4 | 100,000 | 100,000 | 50,000 | Genotyped animals |
| C2 | 100,000 | 10,000 | 500,000 | Marker count |
| C3 | 100,000 | 10,000 | 1,000,000 | Marker count |
| C4 | 100,000 | 10,000 | 2,000,000 | Marker count |

The shared baseline makes ten unique settings. Ten independent runs per setting
give 100 runs. Larger A pedigrees preserve the common core and add ancestors
before other source-order animals. Scenario inputs are prepared by
`R/04_prepare_abc_scenarios.R` from the saved population and nested marker
panels.

## Running and measuring the benchmark

`R/05_run_abc_benchmark.R` runs one scenario replicate in a fresh R process.
It records stage elapsed time, user and system CPU time, process memory and
file I/O counters where the operating system provides them. `R/06_summarise_abc_benchmark.R`
combines completed replicates. `R/07_generate_abc_summary_report.R` and
`R/08_generate_abc_detailed_report.R` produce the statistical tables and plots.

The scripts print the required arguments when called without them. In
particular, scenario preparation requires the population data directory and
the validated nested input directory; a benchmark run requires one prepared
scenario directory, an output directory and a replicate number. Choose a new
output directory for each preparation attempt and run. Preserve the input and
per-run output files if exact reruns or regenerated PCA figures are needed.

This repository includes aggregate tables, analysis summaries and figures.
The full PLINK scenario inputs and per-run PCA score matrices are kept outside
the repository because of their size. The public copy does not include cluster
submission scripts or scheduler records.
