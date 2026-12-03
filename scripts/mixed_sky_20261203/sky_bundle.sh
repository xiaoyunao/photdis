#!/bin/bash
set -u
cd "$SLURM_SUBMIT_DIR"
./run.sh population.py >"population-$SLURM_JOB_ID.log" 2>&1 & census=$!
./fit_apply.sh Gaia-CM10-Omega 10 >"Gaia-Omega-$SLURM_JOB_ID.log" 2>&1 & g=$!
./fit_apply.sh Mix-CM10-Omega 10 >"Mix-Omega-$SLURM_JOB_ID.log" 2>&1 & m=$!
ret=0
for p in "$census" "$g" "$m"; do wait "$p" || ret=1; done
test "$ret" -eq 0 || exit "$ret"
./run.sh geography.py >"geography-$SLURM_JOB_ID.log" 2>&1 & g=$!
./run.sh plot_inputs.py >"figure-inputs-$SLURM_JOB_ID.log" 2>&1 & m=$!
./run.sh evaluation.py sky development_fields development_clusters >"sky-dev-$SLURM_JOB_ID.log" 2>&1 && ./run.sh evaluation.py sky fixed_review_fields >"sky-fields-$SLURM_JOB_ID.log" 2>&1 || ret=1
if test "$ret" -eq 0; then
  ./run.sh validate.py >"validation-$SLURM_JOB_ID.log" 2>&1 & v=$!
  ./run.sh evaluation.py sky fixed_review_clusters faint E-COSMOS ELAIS-N1 GD-1 >"sky-systems-$SLURM_JOB_ID.log" 2>&1 || ret=1
  wait "$v" || ret=1
fi
for p in "$g" "$m"; do wait "$p" || ret=1; done
exit "$ret"
