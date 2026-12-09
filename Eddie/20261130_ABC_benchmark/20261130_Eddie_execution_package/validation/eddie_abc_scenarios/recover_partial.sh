#!/bin/bash
# Finish and verify an existing partial A/B/C package build without streaming master BED again.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_recover
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"

data_root="$HOME/HighlanderLab/jortiz/pca-benchmark/pop-simulation/poblacion/data/cattle-700k"
out="study/abc_inputs/attempt1"
test -d "$data_root" || { echo "Missing cattle input: $data_root" >&2; exit 2; }
test -d "$out" || { echo "Missing partial output: $out" >&2; exit 2; }
test ! -e "$out/PREPARATION_PASSED.txt" || { echo "Output already passed; preserving it."; exit 0; }
/usr/bin/time -v Rscript --vanilla validation/eddie_abc_scenarios/recover_partial.R \
  "$data_root" "$out" > "$out.recovery.stdout" 2> "$out.recovery.time"
