#!/bin/bash
set -eo pipefail
test -f SHA256SUMS.txt || { echo 'Run from the extracted profiling bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > pre_submission_source_check.log
mkdir submitted || { echo 'Already submitted. Inspect submitted/job_id.txt and qstat.' >&2; exit 1; }
qsub -terse -w e -m ea -M s2745345@ed.ac.uk validation/eddie_profile_1m/job.sh | tee submitted/job_id.txt
echo 'One reduced-only profile submitted; no benchmark reruns or simulations.'
