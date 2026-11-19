# Large pedigree continuation: reduced + cached Cholesky only

Approved by Jaime after reviewing the A4 stage diagnostic, 19 November 2026.
Preserve original, cached-full and reduced evidence at completed sizes. Full
A4 preparation was incomplete at the diagnostic25-minute process cap, with
99.96% of sampled preparation in Matrix::Cholesky. This is a censored outcome,
not an intrinsic maximum size. Historical original m1000 timings are separate
from current m50000 results. No missing full-method timing is invented.

Continue n250k,500k,750k,1m, g10000/m50000, with FIVE FRESH unprofiled reduced
runs per size. A partially completed old pair is preserved but is not silently
counted in the new five-run set. Same old frozen fit.R worker and installed A1
library; same input checksum, seed123, rho5/q4/l20/50 trace vectors, uncentered
H, centering0.5/epsilon0.01, one thread. No new simulation or package install.

Output is separate under this bundle's study/nN_g10000_m50000/rep1...rep5/.
Each subprocess is measured with OS time/RSS, includes full rhpca preparation,
keeps all n scores and must use one CHOLMOD factor. Orthogonality, score scaling,
finite spectrum/proportions and same-seed five-run eigenvalue/aligned-score
agreement are checked. These are consistency/reproducibility checks, NOT an
exact full-versus-reduced large-N reference. Earlier small explicit/operator
checks and dependency-closure proof remain in the original study evidence.
The allocation/memory planning gate is heuristic, not proof of fit at1m.

Source entry points: submit.sh sends four arrays of five single-method tasks
and four success-gated summary jobs, sequentially; job.sh loads existing module
and libraries; run.R measures one old reduced worker or summarizes all five.
Requests h_rss64G/48h per fit and4G/1h per summary. No timeout is silently changed.
The five-run CSV summary contains median/IQR, preparation, RSS and dimensions.

Before sending, stop the superseded full-method chain, preserving every file.
The exact old job IDs are62295538,62295540,62295542,62295544,62295546,62295548,
62295549,62295552. This does NOT include the successful recovered A3 job62295534.
qdel cancels processes/queued tasks; it does not delete their saved evidence.
Do not use qdel -u or delete the data folders. Until user confirms cancellation,
assume old work may still be running. submit.sh refuses overlap with queued or running
old622955 recovery-chain tasks. Do not release obsolete holds or resubmit old scripts.

Mac transfer:

    scp output/05_A_reduced_only_20261119.tar.gz s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/

Eddie, after old chain is stopped:

    cd ~/HighlanderLab/jortiz/pca-benchmark
    tar -xzf 05_A_reduced_only_20261119.tar.gz
    cd 05_A_reduced_only_20261119
    bash validation/eddie_reduced/submit.sh
    qstat -u "$USER"

Do not extract over an existing run or repeat submission. submitted/jobs.tsv
records actual IDs and partial submissions. Report a stopped/failed run and
inspect before retrying, not by removing markers. COMPLETE counts should reach20;
SUMMARY_PASSED counts4. Raw fits, logs, checks and job IDs remain per repetition.
Results from the stage profiler are not substituted for these unprofiled times.
