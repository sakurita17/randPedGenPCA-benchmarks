# OPT003 analysis plan and Eddie execution

Prepared21November2026. This is a new versioned scientific comparison; completed
OPT001/OPT002 runs and original Eddie libraries are retained as the reference.

## Analyses to run now

One saved A1 population:n20,000 pedigree animals,g10,000 genotyped,m50,000 markers.
No new simulation, genotype resampling or pedigree extension. This M is identical
to the genotype matrix in the current large pedigree expansion study.

Three genomic implementations:reference getGx(v9003),raw blocked getGx(v9004),
prepared getGx(v9004). Cross with two Masuda solvers:cached-full and reduced-cached.
Three matched repetitions at seed123 per cell, with randomized variant order:
18 sequential fresh R workers in one scheduler job. The reference label does NOT
mean the historical repeated-factorization Masuda method.

Common parameters:rho5,q4,l20,50trace vectors,genotype centering0.5,H uncentered,
epsilon0.01,block500,one requested thread. Preserve all20,000 PCA rows.

## Questions answered by each comparison

- Reference versus blocked:effect of honoring blockSize for ordinary matrices.
- Blocked versus prepared:benefit and memory cost of retaining centered blocks.
- Reference versus prepared:combined practical effect of OPT003.
- Cached-full versus reduced within each genomic variant:does the genomic change
  preserve the earlier solver comparison at this fixed population?

Full Li is constructed once. Its elapsed time is recorded separately and its
saved file hash is validated for each worker. This controls genotype comparisons
without concealing the cost of first-time pedigree preparation.

## Measurements and decision criteria

Time includes genotype preparation, Masuda preparation, Hutch++ and randomized
PCA. Save each component,total,medians,IQR,speedup and peak processRSS. Input
loading is recorded separately and excluded from algorithm timing. Extra fixed
seven-vector Gx/Hx probes are timed separately after PCA and excluded from total.
These probes are not cumulative function times from a profiler. Whole-process
peak RSS includes validation and startup; centered cache object size is separate.

Require paired Gx/Hx relative Frobenius errors<1e-10,trace/eigenvalue/variance/
sign-aligned-score/subspace errors<1e-6,score scalingX=U*d<1e-10,matching full row
IDs,RNGstates,solver dimensions and factor classes. Each worker verifies one
reused CHOLMOD factor. A failed/timed-out/killed worker is not a successful run;
retain logs and resource information. No study/PASSED until all checks succeed.

These tests establish numerical comparability to the frozen randomized algorithm,
not exact-PCA accuracy on the full large population. Do not change missingness
normalization or genomic centering as part of this performance experiment.

## Execution and provenance

Bundle:output/08_A1_OPT003_genomic_20261121.tar.gz.
Builder:validation/make_eddie_opt003_bundle.R.
Submission:validation/eddie_opt003/submit.sh.
Scheduler script:validation/eddie_opt003/job.sh.
Driver:run.R;worker:worker.R;pair checker:summarise.R;versioned installer:install.R.
Full instructions:validation/eddie_opt003/README.md.

Candidate package sources are exported from git commits3f1fbc4(pedigreeTools) and
44af2a2(randPedGenPCA),bothversion9004. Frozen baseline9003 remains in the A1
library. Candidate packages install once into a separate versioned library;
subsequent studies reuse it after hash/version checks. Bundle scripts and package
source are protected by SHA256SUMS. No new job has been submitted during preparation.
One job requests h_rss64G,h_rt8h and end/abort mail to s2745345@ed.ac.uk.

Local checks validated18 workers and12 paired comparisons,actual installation and
reuse from frozen git sources,submission checksum/duplicate/failure guards and
installer rejection of incomplete/mismatched/modified libraries. These small
inputs test the workflow, not the anticipated large speedup.

## After the A1 result

If A1 passes numerically and measured RAM/time support adoption, prepare one
matched million-animal confirmation using ONLY the reduced Masuda solver and the
saved full Li. If full Li is not yet saved, construct it once and retain it with
pedigree/source/library hashes. Do not restart the known expensive unreduced
factorization or the full pedigree-size series. Select resources from A1 evidence.
Alternative inbreeding algorithms and disk-backed genotype caches remain separate
future experiments. Full Li reuse avoids repeated setup; it does not accelerate
its first construction. Hutch++ accuracy against explicit small-H eigendecomposition
is also a separate study and is not claimed as completed here.
