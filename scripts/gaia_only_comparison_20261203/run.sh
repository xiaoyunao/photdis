#!/bin/bash
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
proj=/pscratch/sd/y/yunao/photdis_pipeline
here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
base=$here/base_beb84e21
export PHOTDIS_DATA_ROOT=$proj/data PYTHONPATH=$here:$base/scripts/physical_priors_20261202:$base/scripts:$base/src:$proj/.deps:$proj/.deps/v39_dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd "$here"
exec /usr/bin/time -v python -u "$@"
