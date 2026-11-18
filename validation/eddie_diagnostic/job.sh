#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N pedA_diagnose
#$ -cwd
#$ -j y
#$ -l h_rss=64G
#$ -l h_rt=01:00:00
source /etc/profile
set -eo pipefail
module load R/4.4
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
original="$HOME/HighlanderLab/jortiz/pca-benchmark/02_A_pedigree_g10k_m50k_20261117"
test ! -e diagnostic || { echo 'Existing diagnostic output; preserve it.' >&2; exit 1; }
mkdir diagnostic
overall=0
for method in cholesky reduced; do
  status=0
  /usr/bin/time -v timeout --signal=TERM --kill-after=30s 1500 \
    Rscript --vanilla validation/eddie_diagnostic/stages.R "$original" 250000 "$method" "diagnostic/$method" \
    > "diagnostic/${method}.log" 2>&1 || status=$?
  printf '%s\n' "$status" > "diagnostic/${method}_exit_status.txt"
  cat "diagnostic/$method/progress.log" 2>/dev/null || true
  echo "$method diagnostic exit status: $status (124 means diagnostic time budget reached)"
  if [[ "$status" != 0 && "$status" != 124 ]]; then overall=1; fi
done
exit "$overall"
