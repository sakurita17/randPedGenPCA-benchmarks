#!/bin/bash
# Install frozen package sources or run one independent full-analysis replicate.
#$ -S /bin/bash
#$ -shell yes
#$ -cwd
#$ -j y
#$ -N abc_bench
source /etc/profile
set -euo pipefail
module load R/4.4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1
export GOTO_NUM_THREADS=1
export BLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1

phase="${ABC_PHASE:-pilot}"
source_id=$(cat source_id.txt)
parent="$HOME/HighlanderLab/jortiz/pca-benchmark"
shared="$parent/R-library/4.4"
isolated="$parent/R-library/abc_benchmark_${source_id}/4.4"
export R_LIBS_USER="$isolated:$shared"
mkdir -p logs
sha256sum -c SHA256SUMS.txt > "logs/${JOB_NAME:-abc_bench}.${JOB_ID:-local}.source_check.log"

if [[ "$phase" == install ]]; then
  attempt="${ABC_ATTEMPT:-attempt1}"
  install_logs="installation_logs/${attempt}_${JOB_ID:-local}"
  mkdir -p "$isolated" "$install_logs" study/abc_benchmarks
  # AppleDouble sidecars are metadata, not C/C++ source files. Remove any
  # sidecars left by earlier Mac archive extraction before R CMD INSTALL.
  find packages/pedigreeTools_updated packages/randPedGenPCA \
    -type f -name '._*' -delete
  R CMD INSTALL --preclean --library="$isolated" packages/pedigreeTools_updated \
    > "$install_logs/pedigreeTools.log" 2>&1
  R CMD INSTALL --preclean --library="$isolated" packages/randPedGenPCA \
    > "$install_logs/randPedGenPCA.log" 2>&1
  ABC_EXPECT_PEDIGREETOOLS="$isolated/pedigreeTools" \
  ABC_EXPECT_RANDPEDGENPCA="$isolated/randPedGenPCA" \
  Rscript --vanilla -e 'stopifnot(normalizePath(find.package("pedigreeTools")) == normalizePath(Sys.getenv("ABC_EXPECT_PEDIGREETOOLS")), normalizePath(find.package("randPedGenPCA")) == normalizePath(Sys.getenv("ABC_EXPECT_RANDPEDGENPCA")), as.character(packageVersion("BEDMatrix")) == "2.0.4"); cat("pedigreeTools", as.character(packageVersion("pedigreeTools")), "\\nrandPedGenPCA", as.character(packageVersion("randPedGenPCA")), "\\nBLAS", extSoftVersion()[["BLAS"]], "\\n")' \
    > "$install_logs/verification.log" 2>&1
  ABC_SOURCE_ID="$source_id" ABC_SESSION_FILE="$install_logs/session_info.txt" \
    Rscript --vanilla -e 'writeLines(c(capture.output(sessionInfo()), paste("bundle_source_id:", Sys.getenv("ABC_SOURCE_ID")), paste("BLAS:", extSoftVersion()[["BLAS"]])), Sys.getenv("ABC_SESSION_FILE"))'
  echo "Frozen benchmark packages installed from source $source_id ($attempt)." > study/abc_benchmarks/INSTALL_PASSED
  exit 0
fi

grep -Fq "$source_id" study/abc_benchmarks/INSTALL_PASSED || {
  echo 'Run and inspect the frozen package install first.' >&2; exit 4;
}
scenario="${ABC_SCENARIO:?Submit using validation/eddie_abc_benchmark/submit.sh}"
rep="${ABC_REP:?Missing replicate number}"
attempt="${ABC_ATTEMPT:-attempt1}"
root="study/abc_inputs/attempt1/$scenario"
out="study/abc_benchmarks/$phase/$attempt/$scenario/rep$rep"
test -f "$root/READY" || { echo "Scenario is not READY: $root" >&2; exit 2; }
test ! -e "$out" || { echo "Preserving existing output: $out" >&2; exit 3; }
mkdir -p "$(dirname "$out")"
/usr/bin/time -v -o "$out.time" Rscript --vanilla \
  validation/eddie_abc_benchmark/run_one.R "$root" "$out" "$rep" \
  > "$out.stdout" 2> "$out.stderr"
