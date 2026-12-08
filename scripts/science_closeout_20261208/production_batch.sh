#!/bin/bash
set -euo pipefail
catalogue=${1:?Supply a new final A output directory}
case "$catalogue" in
  /pscratch/sd/y/yunao/photdis_pipeline/data/final_a_catalogue_*) ;;
  *) printf 'Use a new final_a_catalogue_* directory under the Photdis data root.\n' >&2; exit 2 ;;
esac
if [[ -n ${SLURM_ARRAY_TASK_ID:-} ]]; then
    srun -n1 -c "$SLURM_CPUS_PER_TASK" ./run.sh final_a.py partition \
        "$((SLURM_CPUS_PER_TASK-2))" "$catalogue" "$SLURM_ARRAY_TASK_ID" 64
else
    srun -n1 -c "$SLURM_CPUS_PER_TASK" ./run.sh final_a.py finalize "$catalogue"
fi
