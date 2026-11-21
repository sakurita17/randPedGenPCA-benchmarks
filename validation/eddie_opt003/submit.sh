#!/bin/bash
set -eo pipefail
test -f SHA256SUMS.txt || { echo 'Run from the extracted 08_A1_OPT003 bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > pre_submission_source_check.log
mkdir submitted || { echo 'Already attempted submission; inspect submitted/job_id.txt and qstat.' >&2; exit 1; }
qsub -terse -w e -m ea -M s2745345@ed.ac.uk validation/eddie_opt003/job.sh | tee submitted/job_id.txt
echo 'One OPT003 job submitted: 18 sequential PCA workers; no new population simulation.'
