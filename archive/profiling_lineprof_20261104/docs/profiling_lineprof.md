# Local profiling on the Mac with lineprof

The current plan profiles directly on the Mac, with all computation in R.
Eddie is only the source of the previously saved datasets. The Mac already has
lineprof 0.1.9001 (revision `972e71dca0087ed8452e21f914fd612376075d5b`)
and pedigreeTools in its normal user library. No project-local library is needed.

## Population being profiled

These are two genotyping scenarios from **one fixed synthetic population**,
not two independently simulated populations. The dataset generator is
`validation/large_population.R`.

The pedigree contains 20,000 individuals across 10 discrete generations,
including 2,000 founders: each generation contains 2,000 individuals. Founders
have no recorded parents. For each subsequent generation, offspring receive a
randomly sampled sire and dam from disjoint parental pools in the immediately
preceding generation. There is no selection or explicit subdivision into breeds.

Each genotyped individual has 1,000 biallelic markers, encoded as dosages 0, 1
or 2. Founder allele frequencies are drawn independently from Uniform(0.1,0.9).
At each marker, an offspring receives one allele from each parent, with the
transmission probability determined by parental dosage. Markers segregate
independently; linkage, chromosomes and phenotypes are not simulated in this
dataset generator. This is a computational test population, not a complete
biological model.

Genotyping is restricted to generations 9 and 10. All 4,000 eligible genotypes
were simulated once; a fixed random ordering selected the nested subsets. The
generation counts below were verified against the downloaded animal-ID CSVs.

| Characteristic | First scenario | Second scenario |
|---|---:|---:|
| Pedigree individuals | 20,000 | 20,000 |
| Genotyped animals | 500 | 4,000 |
| Percentage of the pedigree genotyped | 2.5% | 20% |
| Genotyped in generation 9 | 240 | 2,000 |
| Genotyped in generation 10 | 260 | 2,000 |
| Non-genotyped animals | 19,500 | 16,000 |
| Genotype matrix dimensions | 500 x 1,000 | 4,000 x 1,000 |

The 500 animals are included in the set of 4,000 and have identical shared
genotypes. The full pedigree is identical in both files. PCA operates on all
20,000 pedigree individuals in both scenarios and returns five components;
its score matrix therefore has 20,000 rows and five columns, not 500/4,000 rows.

The saved local profiles cover **both scenarios**, using uncentered H,
q=4, l=20, 50 Hutch++ trace vectors and PCA seed 123. The original runner used
simulation seed 123+20,000=20,123 and subset-selection seed 123. Reusing the
saved files fixes the input population independently of subsequent RNG calls.
Only the number and identity of genotyped animals change between scenarios;
the underlying pedigree and shared marker values remain fixed.

## Offline HTML report

From the repository root, export the existing profiles without rerunning PCA:

```sh
Rscript validation/export_profile_report.R
open output/profile_local_20261103/profile_report.html
```

The self-contained English HTML can be shared directly. It provides all observed
functions, inclusive and self sampled seconds, direct callers/callees, saved
source code with recorded line attribution, complete sampled stack paths, source
hashes and session information. Click function names for details. The layout is
inspired by the GUIProfiler report described in R Journal RJ-2015-036; it is a
custom export of lineprof data, not output produced by GUIProfiler.

Inclusive times overlap. Self time belongs to the deepest recorded R frame and
can therefore be charged to native interfaces such as `.Call`. Missing line
attribution is shown as unavailable, never inferred from a function total.
In particular, the saved installed pedigreeTools functions have function-level
measurements but no line references. Their saved bodies are included for
inspection without assigning fabricated per-line timings. Recording those
missing line references would require a new profile with source references
retained in the dependency functions. The report itself does not run that work.

## Method and settings

This follows the first-edition Advanced R method requested by the user:
https://adv-r.had.co.nz/Profiling.html. The original site timed out; the package
implementation was checked in https://github.com/hadley/lineprof. lineprof is
deprecated in favour of profvis; this workflow deliberately retains lineprof.

lineprof samples time and R-managed memory through Rprof. It reports `time`,
`alloc`, `release` and `dups`. Memory changes are sampled estimates, not peak
process RSS. We use interval=0.02 seconds and torture=FALSE.

The driver loads the data and sources, activates lineprof, calculates one PCA,
stops profiling, then saves the profile and fit. It reruns PCA but does not
resimulate data. Settings: H, rho=5, q=4, l=20, epsilon=0.01, centred="0.5",
50 trace vectors, seed=123. The two cases share a pedigree of 20,000 animals.

## 1. Download the saved inputs

In the Mac terminal, outside SSH:

```sh
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
mkdir -p eddie_results/followup_genotyped_20261031_182624_492600
scp \
  s2745345@eddie.ecdf.ed.ac.uk:HighlanderLab/jortiz/pca-benchmark/benchmarks/output/followup_genotyped_20261031_182624_492600/data_g500.rds \
  s2745345@eddie.ecdf.ed.ac.uk:HighlanderLab/jortiz/pca-benchmark/benchmarks/output/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  eddie_results/followup_genotyped_20261031_182624_492600/
```

This copies existing files; it submits no Eddie compute job. Older local
population files in archive/ belong to different simulation designs and are
not substitutes for these fixed-pedigree inputs.

## 2. Check the data without running PCA

```sh
Rscript - <<'RS'
library(pedigreeTools)
folder <- "eddie_results/followup_genotyped_20261031_182624_492600"
small <- readRDS(file.path(folder, "data_g500.rds"))
large <- readRDS(file.path(folder, "data_g4000.rds"))
stopifnot(small$n == 20000, large$n == 20000,
          nrow(small$M) == 500, nrow(large$M) == 4000,
          ncol(small$M) == 1000, ncol(large$M) == 1000,
          identical(small$ped, large$ped),
          all(rownames(small$M) %in% rownames(large$M)),
          identical(small$M, large$M[rownames(small$M), , drop=FALSE]))
print(tools::md5sum(file.path(folder, c("data_g500.rds", "data_g4000.rds"))))
cat("Inputs verified: fixed pedigree and nested unchanged genotypes.\n")
RS
```

Preserve the checksums with the reference measurements.

## 3. Run the first profile

These commands calculate PCA. Review the settings before executing them, and
use a new output folder for each attempt. Set thread limits before R starts:

```sh
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript validation/profile_lineprof.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  ../RandPedGenPCA/randPedGenPCA \
  output/profile_local_20261103/g500 \
  FALSE 4 20 50 123
```

The positional arguments mean: uncentered H, q=4, l=20, 50 trace vectors and
seed=123. The driver fixes rho=5, epsilon=0.01 and genotype centering="0.5".
It saves the R session, dependency function definitions and PCA source copies
with checksums. It does not overwrite an existing output folder.

This runs in the local foreground. Keep the terminal process running; closing
it or putting the Mac to sleep can affect completion or elapsed measurements.
There is no internal timeout.

## 4. Explore the saved profile

In R or RStudio on the Mac, with the repository root as working directory:

```r
source("validation/view_lineprof.R")
view_lineprof("output/profile_local_20261103/g500")
```

`shine()` launches a local Shiny application showing time and memory by line
or call. Viewing the saved profile does not recalculate PCA. Source references
are remapped to preserved copies if needed. It is not a standalone HTML file.

Inspect repeated getHx/implicitMasuda calls, sparse solves, Hutch++, QR and
garbage collection. Sampling does not automatically expose the internals of
compiled BLAS, CHOLMOD, C++ or Fortran code.

## 5. Profile the second input

After reviewing the first result, in the same terminal and thread environment:

```sh
Rscript validation/profile_lineprof.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  ../RandPedGenPCA/randPedGenPCA \
  output/profile_local_20261103/g4000 \
  FALSE 4 20 50 123
```

## Outputs and interpretation

Each folder contains lineprof.rds, lineprof.csv, summary.txt, timing.csv,
fit.rds, session information, source snapshots/checksums and captured
pedigreeTools function implementations. lineprof catches errors internally;
the driver separately records whether PCA completed and propagates failure.
A partial profile is not evidence of a completed PCA.

Instrumented time includes profile parsing and must not replace the benchmark
runtime. Measure reference and candidate versions separately without profiling,
on the same Mac with fixed inputs, seeds, settings and environment. Do not
interpret timing differences between Mac and Eddie as code-optimization gains.

The optional validation/lineprof_job.sh remains available for the earlier Eddie
workflow but is not used in this local plan. The alternative Rprof/counters
driver is archived in archive/cleanup_20261102/validation/profile_pca.R.
