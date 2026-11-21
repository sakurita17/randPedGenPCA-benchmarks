#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N gx_prepared_A1
#$ -cwd
#$ -j y
#$ -l h_rss=64G
#$ -l h_rt=08:00:00
source /etc/profile
set -eo pipefail
module load R/4.4
export R_LIBS_USER="$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
sha256sum -c SHA256SUMS.txt > source_verification.log
base="$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116"
# One shared Li preparation, then twelve fresh-process PCA workers sequentially.
# No new simulation, package installation, or historical benchmark modification.
Rscript --vanilla validation/genomic_prepared/run.R eddie study "$base"
