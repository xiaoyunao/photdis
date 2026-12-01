#!/usr/bin/env bash
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
proj=/pscratch/sd/y/yunao/photdis_pipeline
old=/pscratch/sd/y/yunao/photdis_publication_20261201_code
cd "$(dirname "$0")"
export PHOTDIS_DATA_ROOT=$proj/data PYTHONPATH=$PWD:$old/scripts:$old/src:$proj/.deps:$proj/.deps/v39_dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec python -u "$@"
