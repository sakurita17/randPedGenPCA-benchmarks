#!/bin/bash
#$ -S /bin/bash
#$ -shell yes
#$ -N red1m_profile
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
original="$HOME/HighlanderLab/jortiz/pca-benchmark/02_A_pedigree_g10k_m50k_20261117"
test ! -e diagnostic || { echo 'Output already exists; preserve it.' >&2; exit 1; }
mkdir diagnostic
status=0
/usr/bin/time -v timeout --signal=TERM --kill-after=30s 28200 \
 Rscript --vanilla validation/eddie_profile_1m/stages.R "$original" 1000000 reduced diagnostic/reduced \
 > diagnostic/process.log 2>&1 || status=$?
printf '%s\n' "$status" > diagnostic/process_exit_status.txt
analysis=0
Rscript --vanilla validation/eddie_profile_1m/summarise.R diagnostic/reduced > diagnostic/summary.log 2>&1 || analysis=$?
cat diagnostic/summary.log
if [[ "$status" != 0 ]]; then exit "$status"; fi
exit "$analysis"
