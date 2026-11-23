#!/bin/bash
set -eo pipefail
phase="${1:-pilot}"
case "$phase" in pilot|full) ;; *) echo 'Use pilot or full.' >&2; exit 1;; esac
test -f SHA256SUMS.txt || { echo 'Run from the extracted B bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > "pre_submission_source_check_$phase.log"
if [[ "$phase" == full ]]; then test -f study/pilot/PASSED || { echo 'Pilot must pass before the full B1-B4 series.' >&2; exit 1; }; fi
mkdir -p submitted
mkdir "submitted/$phase" || { echo 'Submission already attempted for this phase; inspect job_id.txt and qstat.' >&2; exit 1; }
qsub -terse -w e -m ea -M s2745345@ed.ac.uk -v "PCA_B_PHASE=$phase" validation/eddie_B/job.sh | tee "submitted/$phase/job_id.txt"
echo "B phase $phase submitted. Full series covers B1-B4 only; higher genotyping sizes are not submitted."
