#!/bin/bash
# Validate and finalize the already-saved all-genotyped B100 rep1 result.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_b100_recover
source /etc/profile
set -euo pipefail
module load R/4.4
input="study/abc_inputs/redesign_attempt2/B_n100000_g100000_m50000"
out="study/abc_benchmarks/full/redesign1/B_n100000_g100000_m50000/rep1"
test -f "$out/pca_result.rds" || { echo "Saved PCA result is missing: $out" >&2; exit 2; }
test ! -e "$out/COMPLETE" || { echo "Preserving existing COMPLETE marker." >&2; exit 3; }
/usr/bin/time -v -o "$out.recovery.time" Rscript --vanilla \
  validation/eddie_abc_benchmark/recover_full_genotyped_run.R "$input" "$out"
