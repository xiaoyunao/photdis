#!/bin/bash
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
./run.sh cluster_final.py prepare >cluster-prepare.log 2>&1
./run.sh cluster_final.py physical 8 >cluster-physical.log 2>&1 & physical=$!
./run.sh cluster_final.py empirical 6 >cluster-empirical.log 2>&1 & empirical=$!
rc=0
wait "$physical" || rc=1
wait "$empirical" || rc=1
test "$rc" -eq 0
./run.sh cluster_final.py export >cluster-export.log 2>&1
