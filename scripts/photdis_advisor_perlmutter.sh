#!/usr/bin/env bash
set -eo pipefail

project=/pscratch/sd/y/yunao/photdis_pipeline
workspace=/pscratch/sd/y/yunao/photdis_publication_20261201_code
source /global/common/software/desi/desi_environment.sh main >/dev/null
export PHOTDIS_DATA_ROOT=$project/data
export PYTHONPATH=$workspace/src:$workspace/scripts:$project/.deps:$project/.deps/v39_dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
dest=$PHOTDIS_DATA_ROOT/advisor_comparison_20261201
cd "$workspace"
stage=$1
shift
if [[ $stage == roster ]]; then
    exec python -u scripts/photdis_advisor_roster.py "$dest/roster" --workers "${SLURM_CPUS_PER_TASK:-8}"
elif [[ $stage == score ]]; then
    exec python -u scripts/photdis_advisor_closeout.py "$dest" "$@"
elif [[ $stage == nominal_array ]]; then
    arms=(C M CM CME W-C W-C1 W-C12)
    set -- "${arms[SLURM_ARRAY_TASK_ID]}"
    stage=development
elif [[ $stage == stress_array ]]; then
    arms=(C-K1 CM-K1 C-K2 CM-K2 C-K3 CM-K3 C-K4 CM-K4)
    set -- "${arms[SLURM_ARRAY_TASK_ID]}"
    stage=development
fi
exec python -u scripts/photdis_advisor_models.py "$dest" "$stage" "$@" --workers "${SLURM_CPUS_PER_TASK:-10}"
