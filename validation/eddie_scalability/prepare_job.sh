#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N pcaA1_prepare
#$ -cwd
#$ -j y
#$ -l h_rt=48:00:00
#$ -l h_vmem=64G
source /etc/profile
set -eo pipefail
module load R/4.4
export R_LIBS_USER="$PWD/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla validation/eddie_scalability/prepare.R
Rscript --vanilla validation/eddie_scalability/validate.R
