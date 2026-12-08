#!/bin/bash
set -euo pipefail
root=${1:?catalogue directory}
mode=${2:?pilot, run, or audit}
case "$root" in
  /pscratch/sd/y/yunao/photdis_pipeline/data/final_a_catalogue_*) ;;
  *) printf 'Invalid final catalogue path\n' >&2; exit 2 ;;
esac
case "$mode" in
  run) args=("$((SLURM_CPUS_PER_TASK-2))" "${SLURM_ARRAY_TASK_ID:?missing array index}") ;;
  pilot) args=() ;;
  audit) args=("$SLURM_CPUS_PER_TASK") ;;
  *) exit 2 ;;
esac
srun -n1 -c "$SLURM_CPUS_PER_TASK" ./run.sh catalogue.py "$mode" "$root" "${args[@]}"
