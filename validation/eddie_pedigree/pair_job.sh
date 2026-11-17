#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N pedA_pair
#$ -cwd
#$ -j y
#$ -l h_rt=48:00:00
#$ -l h_vmem=64G
source /etc/profile
set -eo pipefail
module load R/4.4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export R_LIBS_USER="${PCA_BASE_ROOT:?Missing A1 root}/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
mode="${1:?Specify pair or summary}"
attempt="${2:-attempt1}"
if [[ "$mode" == summary ]]; then
  Rscript --vanilla validation/eddie_pedigree/summarise.R full "$attempt"
elif [[ "$mode" == pair ]]; then
  Rscript --vanilla validation/eddie_pedigree/pair.R full "${SGE_TASK_ID:?Submit as an array job}" "$attempt"
else
  echo "Specify pair or summary" >&2
  exit 1
fi
