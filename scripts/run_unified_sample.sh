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
case "$1" in
    pilot|scan) program=unified_sample_scan.py ;;
    calibration) program=unified_sample_calibration.py; shift ;;
    catalogue) program=unified_sample_catalogue.py; shift ;;
    references) program=unified_sample_references.py; shift ;;
    reference-keys) program=unified_sample_reference_keys.py; shift ;;
    training-pool) program=unified_sample_training_pool.py; shift ;;
    model) program=unified_sample_model.py; shift ;;
    deep) program=unified_sample_deep.py; shift ;;
    deep-distance) program=unified_sample_deep_distance.py; shift ;;
    systems) program=unified_sample_systems.py; shift ;;
    validation) program=unified_sample_validation.py; shift ;;
    population) program=unified_sample_population.py; shift ;;
    delivery) program=unified_sample_delivery.py; shift ;;
    hacks) program=unified_sample_hacks.py; shift ;;
    cfis) program=unified_sample_cfis.py; shift ;;
    figures) program=unified_sample_figures.py; shift ;;
    deep-comparison) program=unified_sample_deep_comparison.py; shift ;;
    area) program=unified_sample_area.py; shift ;;
    production) program=unified_sample_production.py; shift ;;
    *) printf 'Unknown unified-sample stage: %s\n' "$1" >&2; exit 2 ;;
esac
srun --input=none -N1 -n1 -c "$SLURM_CPUS_PER_TASK" python "scripts/$program" "$@"
