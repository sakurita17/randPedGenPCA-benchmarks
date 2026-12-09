#!/bin/bash
# Read-only scenario feasibility diagnostic. It writes only reports under study/.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_inspect
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1

sha256sum -c SHA256SUMS.txt > source_verification.log
data_root="$HOME/HighlanderLab/jortiz/pca-benchmark/pop-simulation/poblacion/data/cattle-700k"
out="study/diagnostic/attempt2"
test -d "$data_root" || { echo "Missing cattle input: $data_root" >&2; exit 2; }
test ! -e "$out" || { echo "Preserving existing $out; use a new attempt." >&2; exit 3; }
mkdir -p "$(dirname "$out")"
/usr/bin/time -v Rscript --vanilla validation/eddie_abc_scenarios/inspect.R \
  "$data_root" "$out" > "$out.stdout" 2> "$out.time"
