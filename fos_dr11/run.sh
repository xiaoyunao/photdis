#!/bin/bash
#SBATCH -A desi
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -J dr11-fos
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source /global/common/software/desi/desi_environment.sh main
export PHOTDIS_ROOT=/pscratch/sd/y/yunao/photdis_pipeline
export PYTHONPATH="$PHOTDIS_ROOT/src:$PHOTDIS_ROOT/scripts:$PHOTDIS_ROOT/.deps:$PHOTDIS_ROOT/.deps/v39_dust"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export FOS_WORKERS="${FOS_WORKERS:-24}"
srun --mpi=none -n1 -c "$SLURM_CPUS_PER_TASK" python -u "$1.py"
if [[ "$1" == match ]]; then
    export OMP_NUM_THREADS=8
    srun --mpi=none -n1 -c "$SLURM_CPUS_PER_TASK" python -u prepare.py
fi
