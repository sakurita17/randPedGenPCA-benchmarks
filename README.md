# KinPCA benchmarks

R workflows and results for the examples and benchmarks of the KinPCA paper:
principal component analysis of pedigree, genomic and hybrid relationship
matrices, with and without metafounders.

| Folder | What it contains |
|---|---|
| [`test/small/`](test/small/) | Small two-population example: the 3 x 5 PCA figure with and without metafounders (article Figure 1). Runs in under a minute on a laptop. |
| [`test/scaling/`](test/scaling/) | Cattle scalability benchmark: a simulated 1,200,000-animal population, ten settings and 100 independent PCA runs on the Eddie cluster. |
| [`Eddie/`](Eddie/) | The frozen package sources and Eddie job scripts used for the scalability runs. |

Each folder has its own README with the steps, software versions and what to
expect when running it again.

## Installing the packages

```r
remotes::install_github("sakurita17/pedigreeTools", ref = "optimization/opt002-masuda-solvers")
remotes::install_github("sakurita17/RandPedGenPCA", subdir = "KinPCA", ref = "rename/kinpca")
remotes::install_github("sakurita17/RandPedGenPCA", subdir = "randPedPCA", ref = "rename/kinpca")
```

KinPCA was called `randPedGenPCA` until version 0.0.0.9008; the scalability
runs used that name (see `test/scaling/README.md`).

## Scalability benchmark design

| Series | Pedigree animals | Genotyped animals | SNP markers | Quantity varied |
|---|---:|---:|---:|---|
| Shared baseline | 100,000 | 10,000 | 50,000 | Reference for A, B and C |
| A | 200,000; 500,000; 1,000,000 | 10,000 | 50,000 | Pedigree size |
| B | 100,000 | 25,000; 50,000; 100,000 | 50,000 | Genotyped animals |
| C | 100,000 | 10,000 | 500,000; 1,000,000; 2,000,000 | Marker count |

Ten settings with ten independent replicates each (100 R processes). Each
process rebuilds the pedigree factor and solver before Hutch++ and randomized
PCA. The workflow is in `test/scaling/R/`, numbered 01 to 09:

1. `01_cattle_parameters.R`: population and marker settings.
2. `02_simulate_cattle_founders.R`: founder genomes and available SNP sites.
3. `03_simulate_cattle_population.R`: A/B/AB population and PLINK outputs.
4. `04_prepare_intermediate_inputs.R`: intermediate PLINK packages.
5. `05_prepare_abc_scenarios.R`: the ten benchmark scenarios.
6. `06_run_abc_benchmark.R`: one independent replicate.
7. `07_summarise_abc_benchmark.R`: aggregate run and stage timings.
8. `08_generate_abc_summary_report.R`: statistical tables and figures.
9. `09_generate_abc_detailed_report.R`: detailed tables and PCA figures.

The selected tables, figures and analysis notes are in
`test/scaling/results/20261130_cattle_pedigree_genotype_marker_scalability/`.
The full genotype files (about 815 GiB) and the per-run PCA objects are not in
Git.
