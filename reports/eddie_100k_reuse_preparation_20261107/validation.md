# Reuse of the original Eddie population: preparation checks

The user inspected both saved n=100,000 inputs on Eddie and reported identical
pedigrees and 10,000-by-1,000 marker matrices/IDs, seed 100123 and two eligible
generations. No original remote RDS was downloaded or modified by this work.

The new preparation requires an existing dataset. It replays the original RNG
sequence, including the ORIGINAL sampling calls, and accepts additional stored
marker states only after exact identity with the saved pedigree and genotypes.
This repeats the original simulation computation; it is not a computation-free
extension. The actual saved pedigree object is retained. Source file checksums
must agree before/after recovery. A mismatch stops the job before PCA.

A separately generated small legacy-format fixture (400 animals, 40 genotyped,
40 markers) was replayed. Its saved pedigree and genotypes/IDs were exactly
reproduced, and 240 genotype rows were recovered. The 10% subset exactly equals
the original; all eight subsets are nested and share original marker values.
Intentionally changed pedigree labels and marker values were rejected.
Both extreme paired pilots passed PCA and direct Masuda/HX comparisons.
The real 100,000-animal replay is still unexecuted and must pass on Eddie.

Mock submission verifies that a missing source file is rejected before creating
a submission marker, and that the selected source path is exported to the
preparation job. No real scheduler was contacted. The transfer archive matches
its source manifest and contains no compiled Mac libraries or small-test data.
Scientific PCA packages and all previous numerical results are unchanged.
