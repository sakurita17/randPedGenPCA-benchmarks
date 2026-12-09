#!/bin/bash
# Create immutable, stand-alone PLINK input packages for A/B/C.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_prepare
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"

attempt="${1:-attempt1}"
[[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid attempt label: $attempt" >&2; exit 2; }
data_root="$HOME/HighlanderLab/jortiz/pca-benchmark/pop-simulation/poblacion/data/cattle-700k"
out="study/abc_inputs/$attempt"
test -d "$data_root" || { echo "Missing cattle input: $data_root" >&2; exit 2; }
test ! -e "$out" || { echo "Preserving existing $out; choose a fresh attempt." >&2; exit 3; }
Rscript -e 'stopifnot(requireNamespace("Rcpp", quietly=TRUE))'
mkdir -p "$(dirname "$out")"
/usr/bin/time -v Rscript --vanilla validation/eddie_abc_scenarios/prepare_inputs.R \
  "$data_root" "$out" > "$out.stdout" 2> "$out.time"
