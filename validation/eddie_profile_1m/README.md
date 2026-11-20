# One-million-animal reduced-only profiling diagnostic

Prepared 20 November2026 after completing the20-run large reduced-only study.
Purpose: locate costs behind the3h00m25s median PCA at n 1m, not repeat the
performance study or optimize code before measuring. One reduced + cached
Cholesky execution, same 10k genotyped/50k markers, original pedigree/input
checksums and shared A1 library, one thread, seed 123/rho 5/q 4/l 20/50 trace vectors,
uncentered H/centering0.5/epsilon0.01. No simulation, installation or solver edit.

Source stages.R follows the existing v2 staged diagnostic, adding protocol
metadata and using Rprof sampling interval 0.05s to limit sampling overhead.
Stage wall timings: input verification/loading, getLInv, Masuda preparation,
Hutch++, randomized PCA. START/END records are durable even before completion.
The raw Rprof measurements use R's built-in profiler, the backend underlying
profvis; no profiler package must be installed on Eddie. Both the frozen A1
library and sibling shared dependency library are included (fix from v1).

job.sh requests h_rss 64G and 8h. An external 7h50m timeout leaves room to parse
profiles before the scheduler deadline. Exit124 means this diagnostic budget
was reached, not success or a completed benchmark. Profiling overhead means
these timings must NOT replace any of the five-run benchmark medians. File
metadata/setup checks occur before the first stage log; inspect process.log
for startup errors if progress.log is not yet present.

From the Mac, copy06_n1m_g10k_m50k_profile_20261120.tar.gz to Eddie's pca-benchmark
parent. Extract ONCE into its own new directory. There run:

    bash validation/eddie_profile_1m/submit.sh
    qstat -u "$USER"
    tail -n 20 diagnostic/reduced/progress.log

submit.sh verifies SHA256SUMS and refuses duplicate submission. End/abort mail
is requested for s2745345@ed.ac.uk. The original data, library and other result
folders must stay in place. Do not resubmit old simulations or reduced arrays.

Outputs:
- submitted/job_id.txt: actual profiling job ID (none exists before submission).
- diagnostic/process.log: R messages plus whole-process /usr/bin/time memory.
- diagnostic/process_exit_status.txt: actual R/timeout exit status.
- diagnostic/reduced/progress.log and timings.csv: completed stage wall times.
- diagnostic/reduced/profile_protocol.rds, session_info.txt, library_paths.txt.
- diagnostic/reduced/*.Rprof: raw per-stage samples; keep them for later viewing.
- diagnostic/reduced/*_by_total.csv and *_by_self.csv: all sampled functions.
- diagnostic/reduced/component_times.csv: selected pedigree/genomic functions.
- diagnostic/reduced/profile_status.csv: sampled, no samples, or parsing errors.
- diagnostic/reduced/DIAGNOSTIC_COMPLETE: only when all five stages completed.
- diagnostic/summary.log: stage table and parsing notes.

Inclusive total time includes called functions. Do NOT add getHx to getGx or
count generic and method aliases twice. NO_SAMPLES for a very short stage does
not mean failure or zero cost: consult its measured wall time. A truncated
profile may be partially readable; status records parsing errors explicitly.
Incomplete stages are identified by START without END, not fabricated timings.
The numerical result file stores eigenvalues/trace and solver metadata; this
profile is not a sixth benchmark repetition and does not save a large PCA fit.

Local test n 400/g 100/m 80 completed all stages and summarized short empty
profiles correctly. A separate synthetic parser test verified overlapping
inclusive times, and a fake qsub test verified one-job submission, resources,
source integrity and duplicate guards. These are infrastructure checks, not
one-million-animal profiling results. Actual large stage costs remain unknown.
