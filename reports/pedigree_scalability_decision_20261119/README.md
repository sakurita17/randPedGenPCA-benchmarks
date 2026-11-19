# Evidence for the pedigree scalability comparison

Date: 19 November 2026. Evidence below is from user-pasted Eddie outputs,
not a new download or execution. No pending job configuration is changed.

## Three distinct implementations

1. Original: rebuild the auxiliary block and request solve/factorization on
   repeated calls. Historical reference only for the current large study.
2. Cached full Cholesky (`cholesky`): prepare the complete non-genotyped
   auxiliary system once and reuse its factor.
3. Reduced + cached Cholesky (`reduced`): retain the exact required dependencies,
   prepare the smaller auxiliary system once and reuse its factor. Full H and
   PCA outputs retain all pedigree animals.

## What the evidence currently establishes

| Configuration | Method | Evidence | Interpretation |
|---|---|---|---|
| Historical n100k/g10k/m1000 | Original | PCA61238.773 seconds; one historical run | Completed historical PCA, not a matched m50000 comparison |
| Current A1 n20k/g10k/m50000 | Cached full and reduced | Pilot passed; subsequent chain verified five full COMPLETE markers | Both completed; pilot values are not five-run medians |
| Current A2 n50k/g10k/m50000 | Cached full and reduced | CASE_PASSED reported | Both completed five accepted paired runs |
| Current A3 n100k/g10k/m50000 | Cached full and reduced | Four original COMPLETE markers; recovered fifth task exit0; A4 advanced through predecessor gate | Preserve original and recovery lineage; retrieve final CSV for medians |
| Current A4 n250k/g10k/m50000 | Cached full | Long first attempt showed13h48m wall without method completion; subsequent bounded profile timed out during preparation | Incomplete observation, not a measured final runtime or proof of impossibility |
| A4 stage diagnostic, same inputs | Cached full | 25-minute whole-process diagnostic cap; Matrix::Cholesky1360s approximately,99.96% of sampled preparation; exit124 | Factorization dominated the observed preparation; total completion time unknown |
| A4 stage diagnostic, same inputs | Reduced | getLInv77.263s; preparation8.748s; Hutch++249.799s; PCA496.328s; exit0 | Completed profiled diagnostic; not an unprofiled five-run benchmark |
| n500k,750k,1m | Either method | No completed results supplied | Do not claim success, failure or speedup |

The full A4 auxiliary system has240000 unknowns. The expected reduced system
has8208 unknowns, retaining18208 dependencies; actual large-run diagnostics
must substantiate those dimensions in final tables. The descendant-expansion
population preserves the original genotyped cohort; this design helps keep
the reduced closure fixed and must be disclosed when generalizing results.

## How to report a practical boundary

For every method/scenario retain n,g,m, settings/seeds, code and package hashes,
node, requested/granted RSS and wall limits, total measured time or observed
lower bound, peak RSS, status, scheduler exit/failure, and numerical checks.

Use statuses that distinguish COMPLETED, TIMEOUT_DIAGNOSTIC, CANCELLED,
MEMORY_LIMIT, FAILED and NOT_RUN. A diagnostic25-minute cap is not the same as
an original48-hour scheduler limit. Fetch qacct for task62295538.1 before
assigning its final elapsed time and cancellation classification. Do not treat
sampled preparation time as the total PCA runtime, or a censored run as zero.

Current conclusion: the largest reported completed paired current scenario is
n100k; full n250k was costly and unfinished in the observations, whereas the
reduced diagnostic completed. This does NOT establish that full Cholesky can
never finish at250k or an intrinsic maximum pedigree size.

## Approved continuation, not yet a remote job change

Jaime subsequently agreed to this plan. The reduced-only workflow is documented
in validation/eddie_reduced/README.md. No new remote submission ID is known yet.

Retain both-method comparisons at completed sizes. Document the full-method
A4 cost and censored outcome. Continue large-size reduced measurements only
if Jaime approves that scope, using five unprofiled repetitions and numerical
checks; do not silently relabel a reduced-only run as a two-method comparison.
A confirmed full-method resource boundary would require an explicitly declared
completion/time/memory budget and matching measurements, not inferred limits.
The historical original m1000 results remain a separate reference; an exact
three-method comparison requires matched inputs/settings and resources.
