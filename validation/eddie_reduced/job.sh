#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -l h_rss=64G
#$ -l h_rt=48:00:00
source /etc/profile
set -eo pipefail
module load R/4.4
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
original="$HOME/HighlanderLab/jortiz/pca-benchmark/02_A_pedigree_g10k_m50k_20261117"
mode="${1:?fit or summary}"; n="${2:?pedigree size}"
Rscript --vanilla validation/eddie_reduced/run.R "$mode" "$original" "$n" "${SGE_TASK_ID:-0}"
