#!/bin/bash
set -euo pipefail
root=${1:?final catalogue path}
case "$root" in
  /pscratch/sd/y/yunao/photdis_pipeline/data/final_a_catalogue_20261208) ;;
  *) printf 'Expected the final output path for this release.\n' >&2; exit 2 ;;
esac
pilot=$root"_pilot"
test -f "$pilot/reports/complete.json"
mkdir -p "$root/logs"
exec 9>"$root/.submission.lock"
flock -n 9
test ! -e "$root/production.jobid"
a=$(sbatch --parsable -A desi -C cpu -q shared -n1 -c24 --mem=40G -t 06:00:00 \
  --array=0-63%4 --job-name=photdis-final-a --output="$root/logs/array-%A_%a.log" \
  catalogue_batch.sh "$root" run 9>&-)
a=${a%%;*}
printf '%s\n' "$a" > "$root/production.jobid"
b=$(sbatch --parsable -A desi -C cpu -q shared -n1 -c8 --mem=12G -t 02:00:00 \
  --dependency="afterok:$a" --job-name=photdis-final-verify --output="$root/logs/audit-%j.log" \
  catalogue_batch.sh "$root" audit 9>&-)
b=${b%%;*}
printf '%s\n' "$b" > "$root/audit.jobid"
printf 'Production array %s; audit %s.\n' "$a" "$b"
