#!/bin/bash
# Prepare revised A/B/C inputs from the existing validated packages.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_redesign_prep
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
sha256sum -c SHA256SUMS.txt > preparation_source_check.log
data_root="$HOME/HighlanderLab/jortiz/pca-benchmark/pop-simulation/poblacion/data/cattle-700k"
reuse_root="study/abc_inputs/attempt1"
out_root="study/abc_inputs/redesign_attempt2"
test -f "$reuse_root/PREPARATION_PASSED.txt" || { echo "Validated old inputs missing: $reuse_root" >&2; exit 2; }
test ! -e "$out_root" || { echo "Preserving existing $out_root; choose a new attempt." >&2; exit 3; }
mkdir -p study/abc_inputs
/usr/bin/time -v -o "$out_root.time" Rscript --vanilla \
  validation/eddie_abc_scenarios/prepare_redesign.R \
  "$data_root" "$reuse_root" "$out_root" \
  > "$out_root.stdout" 2> "$out_root.stderr"
