#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N B_genotyped
#$ -cwd
#$ -j y
#$ -l h_rss=64G
#$ -l h_rt=08:00:00
source /etc/profile
set -eo pipefail
module load R/4.4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
phase="${PCA_B_PHASE:?Specify phase through submit.sh}"
sha256sum -c SHA256SUMS.txt > "source_verification_$phase.log"
parent="$HOME/HighlanderLab/jortiz/pca-benchmark"
original="$parent/02_A_pedigree_g10k_m50k_20261117"
updated="$parent/R-library/OPT003_3f1fbc4_44af2a2/4.4"
export R_LIBS_USER="$updated:$parent/R-library/4.4"
if [[ "$phase" == pilot ]]; then
 mkdir -p study
 Rscript --vanilla validation/eddie_B/prepare.R "$original" "$updated" "$parent/shared_inputs/B_n1m_A_20261117" study/preparation eddie
fi
Rscript --vanilla validation/eddie_B/run.R "$phase"
