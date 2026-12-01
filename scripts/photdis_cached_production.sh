#!/usr/bin/env bash
# Run inside a Perlmutter CPU allocation with this script and both statistics modules on the search path.
set -eo pipefail
source /global/common/software/desi/desi_environment.sh main >/dev/null
project=/pscratch/sd/y/yunao/photdis_pipeline
cache_code=/pscratch/sd/y/yunao/photdis_publication_20261201_code
script_dir=$(cd "$(dirname "$0")" && pwd)
export PHOTDIS_DATA_ROOT=$project/data
export PYTHONPATH=$script_dir:$cache_code/scripts:$cache_code/src:$project/.deps:$project/.deps/v39_dust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec python -u "$script_dir/photdis_cached_production.py" "$project/data/advisor_comparison_20261201" "$project/data/advisor_production_comparison_20261201"
