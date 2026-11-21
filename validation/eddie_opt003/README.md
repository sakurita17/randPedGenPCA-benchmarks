# OPT003: matched large-genotype comparison on Eddie

This bundle measures the actual OPT003 package commits, not the earlier standalone
prototype. It does not resimulate a population or overwrite historical libraries.

## Scientific question and design

Does bounded blocking reduce memory, and does reusable genotype preparation reduce
complete Hutch++ plus randomized-PCA runtime without changing numerical results?

| Genomic variant | Packages | Genotype handling |
| --- | --- | --- |
| reference | pedigreeTools0.2.0.9003 / RPG0.0.0.9003 | Frozen original getGx, ordinary matrix processed whole |
| blocked | pedigreeTools0.2.0.9004 / RPG0.0.0.9004 | Raw genotypes, bounded blocks on every product |
| prepared | Same OPT003 packages | Validate/center once, retain blocks and reuse |

Each variant is tested with cached full Cholesky and reduced + cached Cholesky.
These are six cells, three fresh-process repetitions per cell:18 PCA workers.
The word reference here refers to genomic handling, NOT the old repeated-solve
Masuda implementation. We do not rerun that slow original solver.

All scientific settings are fixed: saved A1 n20,000/g10,000/m50,000 input, same
pedigree/genotypes/IDs,seed123,rho5,q4,l20,50Hutch++vectors,uncenteredH,genotype
centering0.5,epsilon0.01,block500,one requested thread. Missing-data convention
remains zero-imputation after centering and the same global denominator. No
normalization per block is introduced. The baseline ignores block500 for ordinary
matrices; the new raw/prepared variants honor it. That is the intended comparison.

A1 is reused because it contains the exact genotype matrix used in the million-
animal pedigree expansion. This isolates genomic changes without repeating the
million-animal inbreeding setup. It is NOT an n1m end-to-end test. At this stage
we do not introduce new genotyped fractions, markers, seeds or a disk backend.

## Timing, memory and correctness

The driver constructs the full A1 Li once and records its time and input/factor
hashes in study/shared_setup.csv. Every worker reads this identical factor.
Li construction has not become faster; its cost is separated transparently.

Each fresh worker measures:
- genotype preparation (including the complete retained cache for prepared);
- Masuda solver preparation;
- Hutch++;
- randomized PCA;
- their sum, plus whole-process peak RSS from /usr/bin/time -v.

A fixed seven-column Gx probe and Hx probe are timed after PCA as Gx_probe_sec
and Hx_probe_sec. These are separate operator microbenchmarks, not the cumulative
time of every internal getGx call. They are NOT added to algorithm total_sec.

Input reads, checksum verification, startup and serialization are outside the
algorithm timer; input loading is also recorded separately. Whole-worker peak
RSS includes all stages and additional post-fit validation, not just the cache.
Raw M remains in RAM for all three variants. Variant order is randomized within
each matched solver/replicate group. All workers run sequentially in one job,
using the same node and avoiding mutual memory/CPU competition. Three repeated
runs use the same seed to measure runtime variability, not statistical PCA accuracy.

Pairwise checks compare each candidate with the frozen reference using the same
solver:relative Frobenius Gx/Hx<1e-10, trace/eigenvalues/sign-aligned scores/
variance proportions/subspace residual<1e-6, score conventionX=U*d<1e-10, matching
row IDs and final RNG states. Also require matching solver dimensions/factor class,
one reused CHOLMOD factor, all full-pedigree output rows. No explicit full G/H or
n-by-n PCA projector is built. study/PASSED is written only after18 workers and
12 paired comparisons succeed. Numerical equivalence to this randomized baseline
is distinct from validating its accuracy against exact large PCA.

Summary reports medians,IQR,time speedups and process peak RSS. Cell medians are
computed separately, so component medians need not sum exactly to the total median.

## Frozen versions and installation

Reference:pedigreeTools4820a1e/RPGa85ab852 (old A1 library).
Updated:pedigreeTools3f1fbc4/RPG44af2a2 (OPT003,version9004).
Packages in this bundle are exported from those git commits, not copied from a
dirty working tree. source_versions.csv records full hashes; SHA256SUMS.txt freezes
all scripts/packages and the expected original A1 source manifest.

The new packages are installed ONCE into a separate versioned library:
~/HighlanderLab/jortiz/pca-benchmark/R-library/OPT003_3f1fbc4_44af2a2/4.4
Dependencies come from existing libraries. An already ready matching library is
verified/reused. An incomplete or mismatched library aborts rather than being
overwritten. The old A1 library stays unchanged. Input and installed scientific
package hashes are checked before every worker; each worker verifies the expected
package versions and paths.

## Mac: copy and connect

From the Mac terminal:

```bash
cd ~/Documents/GitHub/randPedGenPCA-benchmarks
scp output/08_A1_OPT003_genomic_20261121.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

## Eddie: extract and submit once

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
tar -xzf 08_A1_OPT003_genomic_20261121.tar.gz
cd 08_A1_OPT003_genomic_20261121
bash validation/eddie_opt003/submit.sh
```

One job requests h_rss64G,h_rt8h and email on end/abort to s2745345@ed.ac.uk.
The 8h request is a scheduler budget, not a per-method timeout or a predicted
runtime. The new actual large cache's memory use is not yet measured; unexpected
resource failures must be recorded, not interpreted as scientific equivalence.
The submission guard prevents accidental resubmission from the same extraction.
No remote job is submitted by local preparation or tests.

Monitor on Eddie:

```bash
qstat -u "$USER"
cat submitted/job_id.txt
```

The log is gx_OPT003.oJOBID (replaceJOBID with the submitted number).
Progress lines appear after each worker, so installation or an active worker may
be quiet for several minutes. Installation details are in installation.log.
When qstat is empty, inspect the scheduler exit status and these files:

```bash
cat study/PASSED
cat study/summary.csv
cat study/checks.csv
cat study/shared_setup.csv
```

No PASSED means inspect logs before interpreting speedups. All failed outputs are
preserved; this workflow does not silently overwrite, resume or count a failed
worker as a completed repetition.

## Evidence and next decision

Local workflow validation uses n200/g100/m251 with NA and seeds123/456/789 through
the same18-worker pipeline; it validates execution and numerical checks, not large
speed. Existing package tests also cover both H-centering settings and all genotype
centering rules. The next decision follows the real A1 result:adopt the prepared
path if correctness and measured memory/time are acceptable, or inspect blocking
and cache policy if not. Only then run a matched n1m reduced-solver confirmation using a separately
saved full Li; do not restart the already expensive full-system factorization; no need to repeat the whole pedigree-size series.
