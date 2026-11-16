#!/bin/bash
# Submit preparation and one pilot pair. Five full pairs require manual review.
set -eo pipefail
phase="${1:?Specify pilot or full}"
attempt="${2:-attempt1}"
[[ "$phase" == pilot || "$phase" == full ]] || { echo "Specify pilot or full" >&2; exit 1; }
[[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid attempt label" >&2; exit 1; }
test -f source_manifest.csv || { echo "Run from the extracted A1 bundle root." >&2; exit 1; }
if [[ "$phase" == full && ! -f study/PILOT_READY ]]; then
  echo "Summarise and review the pilot before submitting full." >&2; exit 1
fi
mkdir "submitted_${phase}_${attempt}" || { echo "Already submitted. Inspect existing jobs and outputs." >&2; exit 1; }
mail="${PCA_NOTIFY_EMAIL:-s2745345@ed.ac.uk}"
memory="${PCA_JOB_MEMORY:-64G}"
wall="${PCA_JOB_TIME:-48:00:00}"
budget="${PCA_MEMORY_BUDGET_GIB:-56}"
hold=()
if [[ "$phase" == pilot && ! -f study/VALIDATED ]]; then
  prep=$(qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -m ea -M "$mail" \
    -v "PCA_MEMORY_BUDGET_GIB=$budget" validation/eddie_scalability/prepare_job.sh)
  printf '%s\n' "$prep" > "submitted_${phase}_${attempt}/preparation_job.txt"
  hold=(-hold_jid "$prep")
  echo "Preparation job: $prep"
fi
tasks=1
if [[ "$phase" == full ]]; then tasks=1-5; fi
qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -N "pcaA1_${phase}" \
  -t "$tasks" -tc 1 -m ea -M "$mail" "${hold[@]}" \
  validation/eddie_scalability/pair_job.sh "$phase" "$attempt" \
  | tee "submitted_${phase}_${attempt}/array_job.txt"
echo 'Submitted. Monitor with: qstat -u "$USER"'
