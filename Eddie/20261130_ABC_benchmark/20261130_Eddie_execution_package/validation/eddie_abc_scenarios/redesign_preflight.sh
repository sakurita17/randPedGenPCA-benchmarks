#!/bin/bash
# Read-only feasibility check for the revised 100k/10k/50k scenario design.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_redesign_check
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1

attempt="${ABC_PREFLIGHT_ATTEMPT:-attempt1}"
[[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid attempt label: $attempt" >&2; exit 2; }
data_root="$HOME/HighlanderLab/jortiz/pca-benchmark/pop-simulation/poblacion/data/cattle-700k"
out="study/diagnostic/redesign_${attempt}"
test -d "$data_root" || { echo "Missing cattle base: $data_root" >&2; exit 2; }
test ! -e "$out" || { echo "Preserving existing $out; choose a new attempt." >&2; exit 3; }
mkdir -p logs "$(dirname "$out")"
sha256sum -c SHA256SUMS.txt > "logs/abc_redesign_check.${JOB_ID:-local}.source_check.log"
/usr/bin/time -v -o "$out.time" Rscript --vanilla \
  validation/eddie_abc_scenarios/redesign_preflight.R \
  "$data_root" "$out" > "$out.stdout" 2> "$out.stderr"
