#!/bin/bash
set -u
cd "$SLURM_SUBMIT_DIR"
./fit_apply.sh Gaia-CM10-Omega 10 >"Gaia-Omega-$SLURM_JOB_ID.log" 2>&1 & g=$!
./fit_apply.sh Mix-CM10-Omega 10 >"Mix-Omega-$SLURM_JOB_ID.log" 2>&1 & m=$!
ret=0
for p in "$g" "$m"; do wait "$p" || ret=1; done
test "$ret" -eq 0 || exit "$ret"
./run.sh geography.py >"geography-$SLURM_JOB_ID.log" 2>&1 & g=$!
./run.sh plot_inputs.py >"figure-inputs-$SLURM_JOB_ID.log" 2>&1 & m=$!
./run.sh evaluation.py sky development_fields development_clusters >"sky-dev-$SLURM_JOB_ID.log" 2>&1 && ./run.sh evaluation.py sky fixed_review_fields fixed_review_clusters faint E-COSMOS ELAIS-N1 GD-1 >"sky-review-$SLURM_JOB_ID.log" 2>&1 || ret=1
for p in "$g" "$m"; do wait "$p" || ret=1; done
exit "$ret"
