#!/bin/bash
set -u
cd "$SLURM_SUBMIT_DIR"
./fit_apply.sh Mix-C10 10 >"Mix-C10-$SLURM_JOB_ID.log" 2>&1 & c=$!
./fit_apply.sh Mix-CM10 10 >"Mix-CM10-$SLURM_JOB_ID.log" 2>&1 & cm=$!
ret=0
for p in "$c" "$cm"; do wait "$p" || ret=1; done
test "$ret" -eq 0 || exit "$ret"
./run.sh model_job.py apply Gaia-C10 4 GD-1 >"stream-C-$SLURM_JOB_ID.log" 2>&1 || exit 1
./run.sh model_job.py apply Gaia-CM10 4 GD-1 >"stream-CM-$SLURM_JOB_ID.log" 2>&1 || exit 1
./run.sh evaluation.py factor development_fields development_clusters >"factor-dev-$SLURM_JOB_ID.log" 2>&1 || exit 1
./run.sh evaluation.py factor fixed_review_fields fixed_review_clusters faint E-COSMOS ELAIS-N1 GD-1 >"factor-review-$SLURM_JOB_ID.log" 2>&1
