# Experiment B: fixed million-animal pedigree, increasing genotyped subset

First-stage bundle prepared23November2026. Reuses existing scientific packages,
saved pedigree and genotype data. It does not simulate another pedigree or
install another copy of the scientific packages.

## What this bundle runs

1. Pilot B4:n1,000,000/g10,000/m50,000. One frozen-reference genomic run and one
   OPT003 prepared-genotype run, both with reduced + cached CHOLMOD. All million
   PCA rows retained. Same data/seed/settings; numerical gates compare outputs.
2. After the pilot passes, the full command runs B1(g500),B2(g2000),B3(g5000),
   B4(g10000), five independent prepared-genotype reduced runs per scenario.
   These are20 sequential workers in one job; all cases reuse one full Li.

B5(g25k),B6(g50k),B7(g100k),B8(g200k) are NOT submitted by this bundle. They need
additional transmitted genotypes and progressive memory pilots. The current
saved matrix only contains10,000 genotyped animals. These planned scenarios are
retained in docs/experiment_B_OPT003_plan.md; no smaller sizes are substituted.

Settings:rho5,q4,l20,50tracevectors,seed123,Huncentered,genotypecentering0.5,
epsilon0.01,block500,one requested thread. Five repeated runtime measurements
use the same seed; across different g the biological operator changes, so PCA
results are not expected to match across scenarios.

## Persistent input preparation

Read and verify the saved million-animal pedigree from
02_A_pedigree_g10k_m50k_20261117/study/data/pedigrees.csv and the shared A1 genotype
reference. Verify frozen source/input/scientific-library hashes. Require the
existing OPT003 versioned library with commits3f1fbc4/44af2a2 and READY marker.

The first preparation computes full Li once, including the known costly
inbreeding step, and saves it under:
~/HighlanderLab/jortiz/pca-benchmark/shared_inputs/B_n1m_A_20261117/Li.rds

The earlier profile spent about2h46m constructing Li. This first preparation
may therefore take hours even though genotype products are now faster. Durable
START/END messages identify the active stage. Later phases read the saved Li;
its input identity and hashes are checked instead of recomputing inbreeding.
An incomplete or mismatched cache is preserved and rejected, never overwritten.

A fixed permutation of the existing10,000 genotype rows(seed500123) defines nested
subsets. B1-B3 select500,2000,5000 entries from this ordering, then retain original
row order. B4 reuses the original genotype file unchanged. No genotype values are
simulated or altered. ID CSVs,subset matrices,input/factor hashes and the ordering
are preserved in the shared cache. Samples are nested WITHIN the original A1
cohort, not uniform samples of the entire million-animal pedigree. This anchors
the original10,000 genotyped animals for future compatible extensions.

## Validation and measurements

Frozen worker and pair checker come from benchmark commit65754e8. Pilot Gx/Hx
relative errors<1e-10; trace/eigenvalue/sign-aligned score/variance/subspace
errors<1e-6; X=U*d<1e-10; IDs,RNGstates,solverstructure/class must match. Require
one CHOLMOD factor. Pilot one-run results are not five-run benchmark medians.
The pilot resource gate checks measured worker RSS against56GiB safe allowance.

Full runs validate orthogonality,all million score rows,finite outputs and the
same-seed agreement within EACH g. They do not test equality across genotyped
sets or accuracy against exact million-animal PCA. Every process records source
versions/session,seed,input checksums,solverdiagnostics,timings,peakRSS and outputs.
Total algorithm time includes genotype/Masuda preparation,Hutch++ and PCA. Full
Li construction/input loading/checksums are separate. Extra Gx/Hx probes are
separate operator timings and not cumulative function costs. Peak RSS is the
whole worker including validation. Numerical/resource errors stop the phase;
failed/incomplete outputs remain available and are not counted as successful.

## Mac: transfer and connect

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/09_B_n1m_genotyped_20261123.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

## Eddie: submit the pilot once

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
tar -xzf 09_B_n1m_genotyped_20261123.tar.gz
cd 09_B_n1m_genotyped_20261123
bash validation/eddie_B/submit.sh pilot
qstat -u "$USER"
```

One job requests h_rss64G/h_rt8h and end/abort mail to s2745345@ed.ac.uk. The
source is checksum-protected and duplicate submissions of each phase are blocked.
The scheduler budget is not a predicted runtime. The new cache/factorization
cost is reported explicitly, not presented as an OPT003 genotype timing.
Progress is in B_genotyped.oJOBID (replaceJOBID). Stage messages are flushed before
long computations. Pilot completion requires:

```bash
cat study/pilot/PASSED
cat study/pilot/summary.csv
cat study/pilot/checks.csv
cat study/preparation/timings.csv
```

After inspecting successful pilot output, submit all B1-B4 repetitions together:

```bash
bash validation/eddie_B/submit.sh full
```

The full command refuses to submit before study/pilot/PASSED exists. The final
files are study/full/PASSED,summary.csv,measurements.csv,repeat_checks.csv. This
bundle has not yet been submitted remotely during local preparation.
