#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N gx_OPT003
#$ -cwd
#$ -j y
#$ -l h_rss=64G
#$ -l h_rt=08:00:00
source /etc/profile
set -eo pipefail
module load R/4.4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
sha256sum -c SHA256SUMS.txt > source_verification.log
parent="$HOME/HighlanderLab/jortiz/pca-benchmark"
base="$parent/eddie_A1_n20k_g10k_m50k_20261116"
updated="$parent/R-library/OPT003_3f1fbc4_44af2a2/4.4"
shared="$parent/R-library/4.4"
export R_LIBS_USER="$base/R-library/4.4:$shared"
test ! -e study || { echo 'Study output exists; preserve this attempt.' >&2; exit 1; }
Rscript --vanilla validation/eddie_opt003/install.R "$updated" "$base/R-library/4.4" "$shared" > installation.log 2>&1
Rscript --vanilla validation/eddie_opt003/run.R eddie study "$base" "$updated"
