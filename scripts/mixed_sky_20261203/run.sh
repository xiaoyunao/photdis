#!/bin/bash
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
cd "$SLURM_SUBMIT_DIR"
old=/pscratch/sd/y/yunao/photdis_gaia_20261203_code
proj=/pscratch/sd/y/yunao/photdis_pipeline
export PHOTDIS_DATA_ROOT=$proj/data PYTHONPATH=$PWD:$PWD/src:$old:$old/base_beb84e21/scripts/physical_priors_20261202:$old/base_beb84e21/scripts:$old/base_beb84e21/src:$proj/.deps:$proj/.deps/v39_dust
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec /usr/bin/time -v python -u "$@"
