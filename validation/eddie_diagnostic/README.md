# A4 stage diagnostic (18 November 2026)

Revision v2 fixes the dependency-library path omitted from job62400511, which
failed before any numerical stage. It includes both the frozen A1 library and
the shared pca-benchmark/R-library/4.4, as the working benchmark wrappers do.
Namespace errors now name the package/dependency, and unexpected failures
produce nonzero scheduler exit. Use a new v2 bundle directory; preserve v1 logs.

This is not another benchmark repetition. It calls the existing frozen numerical
functions on the existing n250000/g10000/m50000 input, with the original shared
library, seeds, centering and PCA parameters. No original source or input is
changed. START/END records and separate Rprof files identify where CPU is spent:
input loading, getLInv, Masuda preparation, Hutch++, randomized PCA.

The compute job requests h_rss64G and one hour, and runs each of cholesky and
reduced in a fresh R process with an external 25-minute diagnostic budget.
Timeout124 means the diagnostic budget was reached; it is not a successful
benchmark or evidence the numerical method is incorrect. The stage last marked
START without END identifies the unfinished phase. Profiling overhead means
these times must not replace unprofiled benchmark measurements.

The diagnostic can be run independently while repetitions2-5 remain user-held.
Canceling task1 is a separate explicit user action: qdel62295538 -t1. It discards
unfinished computation, with no checkpoint; preserve existing logs and files.
Do not cancel the whole array or release the pending tasks automatically.

Transfer 04_A4_stage_diagnostic_20261118.tar.gz to the same parent folder on
Eddie and extract once. From its extracted root submit:

    qsub -m ea -M s2745345@ed.ac.uk validation/eddie_diagnostic/job.sh

View diagnostic/cholesky/progress.log and diagnostic/reduced/progress.log.
Raw profiles live beside progress.log. Linux process memory and messages are
in diagnostic/cholesky.log and diagnostic/reduced.log; explicit exit statuses
are saved separately. A completed diagnostic creates DIAGNOSTIC_COMPLETE for
that method only. Do not interpret a job exit0 as both methods finishing: the
wrapper deliberately collects both outcomes even if one reaches its time cap.

The code was parsed and all five stages completed on a saved small n400/g100/m80
fixture using the original library. This is an infrastructure test, not evidence
about the cause of the long A4 runtime. No remote submission was made by the
assistant. Real diagnosis requires the output from Eddie.
