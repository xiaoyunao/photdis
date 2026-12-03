#!/bin/bash
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
name=$1
workers=$2
./run.sh models.py fit "$name" "$workers"
./run.sh models.py apply "$name" "$workers"
