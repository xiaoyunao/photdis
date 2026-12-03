#!/bin/bash
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
name=$1
workers=$2
./run.sh model_job.py fit "$name" "$workers"
./run.sh model_job.py apply "$name" "$workers"
