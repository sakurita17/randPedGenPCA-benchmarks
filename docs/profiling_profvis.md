# Local profiling with profvis

The current [production route](production_solver.md) is exact reduction followed
by cached Cholesky for every input size. The profiler uses that same default;
no SOLVER argument is needed for ordinary use. Explicit alternatives remain
available only when reproducing experiments.

The active workflow uses **profvis**, directly in R on the Mac. It produces the
native interactive HTML report, including the flame graph, source code and data
view. The earlier lineprof scripts are historical records in
`archive/profiling_lineprof_20261104/`; their measurements remain unchanged in
`output/profile_local_20261103/`. They are not converted or relabelled as profvis.

Official references:

- https://profvis.r-lib.org/reference/profvis.html
- https://profvis.r-lib.org/articles/faq.html

## What will run

Each command loads a saved dataset, sources the three scientific R files, and
profiles one PCA. It does not simulate a new population. Settings match the
previous local experiments: uncentered H, rho=5, q=4, l=20, epsilon=0.01,
marker centering="0.5", 50 trace vectors, PCA seed=123, one computational thread.
profvis uses a 0.02-second sampling interval, elapsed timing, no GC torture and
no automatic reruns. All available call frames are retained (`simplify=FALSE`).
Data loading, source preparation, hashing and HTML export are outside the
measured PCA. Instrumented elapsed time includes profile processing and must
not be used as an unprofiled performance benchmark. Timing mode and profiler
overhead differ from the historical lineprof runs.

## Population

Both cases share the same synthetic pedigree of 20,000 individuals in 10
generations, with 2,000 individuals per generation. Founders have no recorded
parents. Later individuals have a randomly selected sire and dam from disjoint
pools in the preceding generation. There is no selection or explicit breed
subdivision. Genotyped animals have 1,000 independent biallelic markers encoded
as dosages 0/1/2; linked chromosomes and phenotypes are not simulated.

The saved genotypes come from the last two generations. The 500-animal set is
nested within the 4,000-animal set, with identical shared genotypes and pedigree.

| Setting | Case 1 | Case 2 |
|---|---:|---:|
| Pedigree individuals | 20,000 | 20,000 |
| Genotyped individuals | 500 | 4,000 |
| Non-genotyped individuals | 19,500 | 16,000 |
| Genotyped in generation 9 | 240 | 2,000 |
| Genotyped in generation 10 | 260 | 2,000 |
| Marker matrix | 500 × 1,000 | 4,000 × 1,000 |
| PCA score matrix | 20,000 × 5 | 20,000 × 5 |

The original simulation seed was 20123; subset selection and PCA seed were 123.
The downloaded input RDS files fix the actual population independently of RNG
calls in later sessions. Input hashes are saved with each new profile.

## 1. Prepare packages and source references once

In the **Mac terminal**, from the repository root:

```sh
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
Rscript -e 'for (p in c("profvis", "htmlwidgets", "rmarkdown")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

If any are missing, install those packages from the R console:

```r
install.packages(c("profvis", "htmlwidgets", "rmarkdown"))
```

To see the actual lines of `getHx` and `implicitMasuda`, the dependency needs
source references. Run this in the **Mac terminal**:

```sh
R CMD INSTALL --with-keep.source ../pedigreeTools
```

This installs the local dependency source in the normal R library, retaining
source references. It does not edit its source or create a project R-library.
Use the frozen dependency source version; record a new code baseline if that
source has changed. Restart RStudio's R session after reinstalling. Verify:

```sh
Rscript -e 'source("validation/profvis_utils.R"); print(profvis_source_status())'
```

All `source_available` entries should be TRUE (including `prepareMasuda` in
the optimized package). The driver checks this
before starting PCA. It also locates the Pandoc bundled with RStudio on the Mac
to export a single self-contained HTML file. No report is published online.

## 2. Profile 500 genotyped animals

In the **Mac terminal**:

```sh
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

Rscript validation/profile_profvis.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g500.rds \
  ../RandPedGenPCA/randPedGenPCA \
  output/profvis_local_20261104/g500 \
  FALSE 4 20 50 123
```

The positional arguments are dataset, package source root, new output folder,
H centering, q, sketch width l, trace vectors and seed. Existing output folders
are rejected so an earlier run cannot be overwritten.

## 3. Profile 4,000 genotyped animals

Use the same terminal and thread settings:

```sh
Rscript validation/profile_profvis.R \
  eddie_results/followup_genotyped_20261031_182624_492600/data_g4000.rds \
  ../RandPedGenPCA/randPedGenPCA \
  output/profvis_local_20261104/g4000 \
  FALSE 4 20 50 123
```

## 4. Open and share the native report

After the command prints `Finished`, open its HTML directly from the terminal:

```sh
open output/profvis_local_20261104/g500/profile.html
open output/profvis_local_20261104/g4000/profile.html
```

Alternatively, in the **RStudio console**, load the helper and open a saved run:

```r
setwd("~/Documents/GitHub/randPedGenPCA-benchmarks")
source("validation/view_profvis.R")
view_profvis("output/profvis_local_20261104/g500")
```

The HTML is a native profvis report saved with `htmlwidgets::saveWidget` and can
be sent directly to Gregor. It needs no running R/Shiny server. No custom viewer
or custom profiling HTML is used. The helper can rebuild missing HTML from the
saved profvis object or raw Rprof file without executing PCA again.

## 5. Read the report

Start with the complete flame graph and the Data view. Inspect the route from
`rhpca.pedigree` through `getHx`, `implicitMasuda`, sparse `solve` and Cholesky;
also inspect trace estimation, QR and other branches rather than filtering them
out. Hover over a block for time information, and select source-linked blocks
to find the corresponding code. Source references expose the dependency code;
they do not expose the internals of compiled numerical libraries.

Parent time includes all its nested calls. A `tryCatch` or `getHx` block can be
large because it contains the expensive operation. Those times must not be
added together. Self time is attributed to the deepest recorded frame; native
work may appear under `.Call`. Sampled memory allocations are not peak RSS.
The native profvis interface uses milliseconds in parts of its display:
1,000 ms equals 1 second. CSV summaries from summaryRprof use seconds.

The old profiles pointed to Cholesky inside a sparse solve. The new profiles
must be inspected before claiming the same proportions or any speedup. No
optimization is implemented by changing the profiler.

The separate cached-factorization change OPT-001 is documented in
[the optimization record](optimization_OPT001.md). Its candidate profiles must
use a new directory such as `output/profvis_OPT001_20261105/`, preserving the
original baseline reports. Large before/after runs have not been performed by
the implementation smoke checks.

## Saved files and numerical checks

Each run saves `profile.html` (native report), `profvis.rds` (native widget),
`profile.Rprof` (raw measurements), `fit.rds`, `timing.csv`, `settings.rds`,
`functions_by_total.csv`, `functions_by_self.csv`, `summary.txt`, input/source
hashes, dependency source status, saved source files and session information.

Check a completed run, optionally against the previous fit for the same case:

```sh
Rscript tests/check_profvis_outputs.R \
  output/profvis_local_20261104/g500 \
  output/profile_local_20261103/g500/fit.rds
```

The checker verifies the native widget/report, successful PCA, finite scores,
eigenvalue-scaled score convention and, when supplied, comparable previous
eigenvalues and score coordinates. Use identical inputs, seed, settings and
scientific code. Profiling observations themselves will vary between runs.

For the three current solver alternatives and their measured comparisons, see
[OPT-002](optimization_OPT002.md). Optional profiler arguments after the seed are
`SOLVER TOL MAXITER`, for example `reduced 1e-10 1000`. Source snapshots include
PCG/reduction helpers and getGx. Use a new output folder for every profile;
the old baseline profiles must remain unchanged.
