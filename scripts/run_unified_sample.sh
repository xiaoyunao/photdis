#!/bin/bash
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o logs/%x_%A_%a.out
set -eo pipefail
root=/pscratch/sd/y/yunao/photdis_pipeline
cd "${PHOTDIS_CODE_ROOT:-$root}"
source /global/common/software/desi/desi_environment.sh main
export PHOTDIS_DATA_ROOT="$root/data"
export PYTHONPATH="$PWD/src:$PWD/scripts:$root/.deps:$root/.deps/v39_dust"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -N1 -n1 -c "$SLURM_CPUS_PER_TASK" python scripts/unified_sample_scan.py "$@"
