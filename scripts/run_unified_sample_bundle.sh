#!/bin/bash
# Run a disjoint set of the 48 frozen production shards, one Slurm rank per node.
set -eo pipefail
root=/pscratch/sd/y/yunao/photdis_pipeline
code=/pscratch/sd/y/yunao/photdis_unified_science_code
if [[ $# -ne "$SLURM_JOB_NUM_NODES" ]]; then
    printf 'Expected one production shard per allocated node\n' >&2
    exit 2
fi
cd "$code"
source /global/common/software/desi/desi_environment.sh main
export PHOTDIS_DATA_ROOT="$root/data"
export PYTHONPATH="$code/src:$code/scripts:$root/.deps:$root/.deps/v39_dust"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PHOTDIS_PRODUCTION_INDICES="$*"
srun --input=none --kill-on-bad-exit=0 -N "$SLURM_JOB_NUM_NODES" -n "$SLURM_JOB_NUM_NODES" \
    --ntasks-per-node=1 -c "$SLURM_CPUS_PER_TASK" \
    --output="$root/logs/photdis-unified-production_bundle_%j_%t.out" \
    bash -c '
        read -r -a indices <<<"$PHOTDIS_PRODUCTION_INDICES"
        index="${indices[SLURM_PROCID]}"
        printf "Production shard %s\n" "$index"
        exec python scripts/unified_sample_production.py production --index "$index" --count 48 --workers 34
    '
