# One-million-animal profile: measured bottlenecks

Job 62584526 completed successfully. Population: 1,000,000 pedigree animals, 10,000 genotyped, 50,000 markers; reduced + cached Cholesky. Evidence is transcribed from user-pasted output; raw profiles remain on Eddie.

The five measured stages total 10657.951 seconds. getLInv accounts for 93.48% of this sum: 9,963.004 seconds (2 h 46 min 3 s). Subsequent user-pasted by-total and by-self excerpts identify inbreeding at 9,934.15 sampled seconds (99.99% of sampled getLInv time). The observed call chain is getLInv -> getDInv -> getD -> inbreeding. Matrix::Diagonal is a parent evaluating the expensive argument, not an independent 2.76-hour allocation cost. Sampled time (9,935.25 s for the stage) differs from elapsed time (9,963.004 s); retain both definitions.

Masuda preparation takes 8.573 seconds, Hutch++ 223.947 seconds and randomized PCA 442.351 seconds. Their combined elapsed time is 674.871 seconds (11 min 15 s). getGx is the dominant nested cost of Hutch++ and PCA: 204.75 and 408.60 sampled seconds respectively. center_genotype_block accounts for 179.75 and 359.55 sampled seconds, nested inside getGx. These inclusive times must not be added to their parents. The centering function's inclusive time includes its callees and is not solely its own arithmetic.

This shows two distinct targets: getLInv for end-to-end runtime; genotype preparation/centering for repeated H products. Masuda is no longer the dominant cost in this reduced run. The getLInv excerpts now identify inbreeding; the internal cost of genotype centering still requires its own detailed profile. The selected component table intentionally excludes getLInv; its absence does not imply negligible cost.

This is one profiled diagnostic, not an additional unprofiled benchmark replicate. Do not replace the existing five-run medians with these timings. No package source was changed. The previously generated Monday PDFs predate this evidence and require updating.

## Implementation inspection and next action

Local source inspection: pedigreeTools/R/pedigree.R defines getLInv as relfactorInv, which calls getDInv; Dmat calls inbreeding to obtain Mendelian sampling variances. With gamma=NULL, inbreeding already calls compiled C via .Call(pedigree_inbreeding, ped), implemented in pedigreeTools/src/pedigree.c. Merely translating this wrapper into C++ is therefore not a demonstrated remedy. The sampling result localizes the native call, not individual C lines. Verify the exact installed/frozen implementation before changing it.

For repeated analyses of an identical, immutable pedigree, cache the full Li once with exact pedigree identity, ID order, source/package versions and checksums, and report its initial computation separately. This avoids repeated preparation, but does not speed up a first-time pedigree computation. Never reuse a prefix factor for a different pedigree without validation, set inbreeding to zero, or replace full-pedigree Li by the reduced Masuda factor: those can change the full H operator. Investigate algorithmic alternatives only with coefficient/operator equivalence checks against the frozen implementation. Deeper ancestry in the expanding study is a plausible cost driver, not proven by this single profile.
