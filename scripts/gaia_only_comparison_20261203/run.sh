#!/bin/bash
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
proj=/pscratch/sd/y/yunao/photdis_pipeline
old=/pscratch/sd/y/yunao/photdis_publication_20261201_code
here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
export PHOTDIS_DATA_ROOT=$proj/data PYTHONPATH=$here:/pscratch/sd/y/yunao/photdis_physics_20261202_code:$old/scripts:$old/src:$proj/.deps:$proj/.deps/v39_dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd "$here"
exec /usr/bin/time -v python -u "$@"
