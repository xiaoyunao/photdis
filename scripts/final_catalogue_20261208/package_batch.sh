#!/bin/bash
set -euo pipefail
root=${1:?catalogue path}
repo=${2:?archived paper assets}
srun -n1 -c "$SLURM_CPUS_PER_TASK" ./run.sh paper_package.py "$root" "$repo" "$root/paper_inputs"
