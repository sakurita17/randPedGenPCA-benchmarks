#!/bin/bash
set -eo pipefail
test -f SHA256SUMS.txt || { echo 'Run from the extracted genomic comparison bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > pre_submission_source_check.log
mkdir submitted || { echo 'Submission already attempted; inspect submitted/job_id.txt and qstat before taking any action.' >&2; exit 1; }
qsub -terse -w e -m ea -M s2745345@ed.ac.uk validation/genomic_prepared/job.sh | tee submitted/job_id.txt
echo 'One job submitted: twelve sequential PCA workers, two genomic implementations, two Masuda solvers, three paired repetitions. No simulation or installation.'
