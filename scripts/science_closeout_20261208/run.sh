#!/bin/bash
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
cd "${SLURM_SUBMIT_DIR:?Use allocated Slurm resources}"
prior=/pscratch/sd/y/yunao
mix=$prior/photdis_mixed_sky_20261203_code
gaia=$prior/photdis_gaia_20261203_code
archive=$gaia/base_beb84e21
proj=$prior/photdis_pipeline
export PHOTDIS_DATA_ROOT=$proj/data PYTHONPATH=$PWD:$prior/photdis_three_results_20261203_code:$mix:$mix/src:$gaia:$archive/scripts/physical_priors_20261202:$archive/scripts:$archive/src:$proj/.deps:$proj/.deps/v39_dust
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec /usr/bin/time -v python -u "$@"
