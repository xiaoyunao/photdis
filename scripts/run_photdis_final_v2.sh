#!/bin/bash
# Run inside an allocated NERSC CPU step with the versioned code checkout.
set -euo pipefail
code=${PHOTDIS_V2_CODE_ROOT:?Set PHOTDIS_V2_CODE_ROOT to the versioned checkout}
data_root=${PHOTDIS_DATA_ROOT:-/pscratch/sd/y/yunao/photdis_pipeline/data}
runtime_root=${PHOTDIS_RUNTIME_ROOT:-/pscratch/sd/y/yunao/photdis_pipeline}
set +u
source /global/common/software/desi/desi_environment.sh main
set -u
export PHOTDIS_DATA_ROOT="$data_root"
export PYTHONPATH="$code/src:$code/scripts:$runtime_root/.deps:$runtime_root/.deps/v39_dust"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
stage=$1
shift
case "$stage" in
    population|systems|branches) ;;
    evidence) set -- --coverage "$@" ;;
    *) printf 'Unrecognized analysis stage %s\n' "$stage" >&2; exit 2 ;;
esac
exec python "$code/scripts/photdis_final_v2_$stage.py" "$@"
