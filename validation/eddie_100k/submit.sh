#!/bin/bash
# Run from the extracted frozen bundle root on an Eddie login node.
set -eo pipefail
phase="${1:?Specify pilot or full}"
attempt="${2:-attempt1}"
if [[ "$phase" != pilot && "$phase" != full ]]; then echo "Specify pilot or full" >&2; exit 1; fi
if [[ ! "$attempt" =~ ^[A-Za-z0-9_-]+$ ]]; then echo "Invalid attempt label" >&2; exit 1; fi
test -f source_manifest.csv || { echo "Run this script from the extracted bundle root." >&2; exit 1; }
if [[ "$phase" == full && ! -f study/PILOT_READY ]]; then
  echo "Summarise and pass the two pilot tasks first. See RUN_ON_EDDIE.md." >&2; exit 1
fi
if [[ "$phase" == pilot && ! -f study/data/READY ]]; then
  existing="${PCA_EXISTING_DATASET:-$HOME/HighlanderLab/jortiz/pca-benchmark/benchmarks/output/large_20261031_173026_760549/data_100000.rds}"
  test -f "$existing" || { echo "Existing population not found: $existing" >&2; exit 1; }
fi
marker="submitted_${phase}_${attempt}"
mkdir "$marker" || { echo "This phase/attempt was already submitted; inspect qstat and logs." >&2; exit 1; }
mail="${PCA_NOTIFY_EMAIL:-s2745345@ed.ac.uk}"
memory="${PCA_JOB_MEMORY:-32G}"
wall="${PCA_JOB_TIME:-48:00:00}"
if [[ "$phase" == pilot ]]; then
  hold=()
  if [[ ! -f study/data/READY ]]; then
    prep=$(qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -m ea -M "$mail" \
      -v "PCA_EXISTING_DATASET=$existing" validation/eddie_100k/prepare_job.sh)
    printf '%s\n' "$prep" > "$marker/preparation_job.txt"
    hold=(-hold_jid "$prep")
    echo "Preparation job: $prep"
  fi
  qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -N pca100_pilot -t 1-2 -tc 1 -m ea -M "$mail" "${hold[@]}" \
    validation/eddie_100k/pair_job.sh pilot "$attempt" | tee "$marker/array_job.txt"
else
  qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -N pca100_full -t 1-24 -tc 2 -m ea -M "$mail" \
    validation/eddie_100k/pair_job.sh full "$attempt" | tee "$marker/array_job.txt"
fi
echo "Submitted. Monitor with: qstat -u \"\$USER\""
