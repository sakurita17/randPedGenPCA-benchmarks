#!/bin/bash
# Run one independent replicate of the revised A/B/C design.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_redesign
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 GOTO_NUM_THREADS=1 BLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
source_id=$(cat source_id.txt)
parent="$HOME/HighlanderLab/jortiz/pca-benchmark"
shared="$parent/R-library/4.4"
isolated="$parent/R-library/abc_benchmark_${source_id}/4.4"
export R_LIBS_USER="$isolated:$shared"
sha256sum -c SHA256SUMS.txt > "logs/${JOB_NAME:-abc_redesign}.${JOB_ID:-local}.source_check.log"
grep -Fq "$source_id" study/abc_benchmarks/INSTALL_PASSED || { echo 'Frozen package installation is not verified.' >&2; exit 4; }
scenario="${ABC_SCENARIO:?Missing scenario}"
rep="${ABC_REP:?Missing replicate}"
attempt="${ABC_RESULT_ATTEMPT:-redesign1}"
input="study/abc_inputs/redesign_attempt2/$scenario"
out="study/abc_benchmarks/full/$attempt/$scenario/rep$rep"
test -f "$input/READY" || { echo "Scenario is not READY: $input" >&2; exit 2; }
test ! -e "$out" || { echo "Preserving existing output: $out" >&2; exit 3; }
mkdir -p "$(dirname "$out")"
/usr/bin/time -v -o "$out.time" Rscript --vanilla \
  validation/eddie_abc_benchmark/run_one.R "$input" "$out" "$rep" \
  > "$out.stdout" 2> "$out.stderr"
