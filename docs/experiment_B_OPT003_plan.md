# Experiment B after OPT003: readiness and staged design

23 November2026. The user asks whether the completed OPT003 comparison permits
moving to Experiment B. This plan refers to the original scalability specification
provided in the attachment82f8e6f6-9db6-4359-9788-43e7e127a454.

## Fixed design

Keep the saved million-animal pedigree fixed and50,000 markers. Vary only the
number of genotyped animals across the intended scenarios:

| Scenario | Pedigree n | Genotyped g | Markers m | Genotyped percent |
| --- | ---: | ---: | ---: | ---: |
| B1 | 1,000,000 | 500 | 50,000 | 0.05 |
| B2 | 1,000,000 | 2,000 | 50,000 | 0.2 |
| B3 | 1,000,000 | 5,000 | 50,000 | 0.5 |
| B4 | 1,000,000 | 10,000 | 50,000 | 1 |
| B5 | 1,000,000 | 25,000 | 50,000 | 2.5 |
| B6 | 1,000,000 | 50,000 | 50,000 | 5 |
| B7 | 1,000,000 | 100,000 | 50,000 | 10 |
| B8 | 1,000,000 | 200,000 | 50,000 | 20 |
| B9 | 1,000,000 | 500,000 | 50,000 | 50 |
| B10 | 1,000,000 | 800,000 | 50,000 | 80 |

Use OPT003 prepared genomic products with the validated reduced cached-Cholesky
solver as the preferred speed path. Do not restart the already costly million-
animal full non-genotyped factorization or historical repeated-solve method.
Freeze commits3f1fbc4/44af2a2 and record every deliberate backend change.
Retain original settings:rho5,q4,l20,50tracevectors,uncenteredH,genotypecentering0.5,
epsilon0.01,seed123,one requested thread. The original B protocol calls for FIVE
fresh-process runtime repetitions per scenario; the previous OPT003 comparison
used three and should not silently redefine the B protocol.

## Inputs to prepare before submission

Reuse the saved million-animal pedigree, preserve its ID order and hash it.
Compute full Li once if no verified saved copy exists, save it with pedigree,
source and library hashes, and reuse it for every g. First-time inbreeding is
still expensive; OPT003 has not accelerated that calculation.

Only10,000 animals currently have the saved A1 genotypes. More genotyped animals
require additional genotype preparation, not merely selecting more rows from the
existing matrix. Use nested ID sets with a frozen selection policy and preserve
existing marker/animal values. One compatible policy is to subsample the existing
10,000 for B1-B3, retain them for B4, and add a fixed ordered set of further animals
for B5-B10. This anchors the old cohort and changes generation composition as g
grows; document that design explicitly rather than calling it uniform sampling
of the entire pedigree. Alternative cohort selection requires a separately
specified master ID ordering; do not choose independently at each g.

Genotypes should follow the existing transmission model, with the same marker
identities and preserved A1 values. Simulate/recover missing genotypes by marker
blocks with deterministic streams and verify overlap. Do not generate independent
unrelated genotype rows for descendants while claiming to preserve the original
pedigree-genotype model. The A1 and extension source scripts supply the parent
structure and original marker streams. The existing bundle09 completed B1-B4. Extra genotypes and a submission
bundle for B5-B10 have not yet been prepared. Do not increase counts in
bundle09: its saved inputs contain at most10,000 genotyped animals.

## Resource gates

The prepared cache retains all centered blocks in RAM. Raw integers plus cached
doubles alone require12*g*m bytes, before Li, solver factors, R overhead and
preparation temporaries:

| g | Raw M + centered cache payload (GiB) |
| ---: | ---: |
| 10,000 | 5.59 |
| 25,000 | 13.97 |
| 50,000 | 27.94 |
| 100,000 | 55.88 |
| 200,000 | 111.76 |
| 500,000 | 279.40 |
| 800,000 | 447.03 |

These are payload calculations, NOT measured process peaks or safe resource
requests. A64GiB request cannot hold the B8 raw+cache payload; B7 leaves little
room for the other objects. Even B6 needs a measured pilot because solver fill
and retained ancestry change with the genotyped set. Run a full-n B4 confirmation
first, then progressively raise g and measure peak RSS. Large g needs a larger
allocation or an explicitly evaluated storage/cache policy. The existing raw
file-backed block path and a future bounded prepared cache are distinct methods;
do not silently replace the prepared method midway through the series.

If resources cannot support a case, retain the planned n/g/m and record
NOT_RUN_RESOURCE_LIMIT with the reason; do not silently shrink the scenario.

## Measurements and progression

For each g,record genotype simulation/preparation separately, shared full-Li
construction separately, genotype-cache preparation, Masuda/factor setup,
Hutch++, randomized PCA, fixed-probe Gx/Hx timings, total measured algorithm time,
process peak RSS, retained size/internal dimension, factor count/class and result
status. Summarize five successful runs using median/IQR. Keep all million PCA rows.

Numerical gates should reuse the existing operator/reference small-case tests
and compare the same B4 inputs across genomic variants when feasible. Across
different g the biological operator changes, so PCA results are NOT expected to
be equal across scenarios. Reproducibility checks compare repeated runs WITHIN
a fixed scenario, and method-agreement checks use identical inputs/seed.

OPT003 A1 results support proceeding, but they do not establish memory feasibility,
scaling or a6.31x speedup for every g at n1m. B1-B4 completed with all20 workers and repeat checks passed (job62660508).
B5-B10 require genotype extension and progressive resource pilots before
submitting five-run measurements. The full Li cache already exists and must
be reused after identity/hash verification.

## Scope update: maximum 800,000 genotyped animals

User decision23November2026:retain the existing1,000,000-animal pedigree;
extend genotyping through B9=500,000 and B10=800,000. There is no planned
1,000,000-genotyped case. B1-B4 completed; B5-B10 remain preparation targets.
This changes the maximum genotyped count, not pedigree size.

The extension must replay the original marker-level founder/transmission
streams and propagate alleles through existing parent IDs. Verify exact overlap
with the original10,000 by every marker block before accepting new inputs.
A fixed master ID ordering must contain the existing cohort first and append
additional eligible individuals, so larger scenarios contain the smaller ones.
Store parent/marker/seed/source hashes, overlap checks and selection IDs.
Do not manufacture new descendant genotypes independently of their parents.

At g800,000,m50,000, centered doubles alone require298.02GiB; integers plus
centered doubles require447.03GiB before all other objects and temporaries.
These payloads do not establish an available Eddie allocation. A runnable
large-case job needs verified resource capacity or an explicitly validated
file-backed block strategy; current in-RAM prepared code cannot simply be
submitted with64G. Evaluate the storage strategy before preparing all sizes.

Keep one full Li cache and distinct extension inputs. A successful pilot for
each larger size is required before its repeated measurements. Existing
B1-B4 evidence remains the completed result set until these jobs actually run.
