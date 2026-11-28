#!/bin/bash
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o logs/%x_%A_%a.out
set -euo pipefail
if [[ -z ${SLURM_JOB_ID:-} || $(hostname) != nid* ]]; then
    echo 'Run on an allocated NERSC compute node.' >&2
    exit 2
fi
root=${PHOTDIS_DATA_ROOT:-/pscratch/sd/y/yunao/photdis_pipeline/data}
base="$root/unified_sample_20261127/deep/inputs"
mkdir -p "$base"

fetch() {
    local name=$1 bytes=$2 url=$3 dest="$base/$1"
    if [[ ! -f $dest ]]; then
        curl --location --fail --show-error --retry 3 --connect-timeout 15 \
            --max-time 2700 --continue-at - --output "$dest.partial" "$url"
        [[ $(stat -c '%s' "$dest.partial") == "$bytes" ]]
        mv -- "$dest.partial" "$dest"
    fi
    [[ $(stat -c '%s' "$dest") == "$bytes" ]]
    sha256sum "$dest" > "$dest.sha256.tmp"
    mv -- "$dest.sha256.tmp" "$dest.sha256"
    printf '%s received %s bytes\n' "$name" "$bytes"
}

vault=https://ws-cadc.canfar.net/vault/files/clauds/desprez/PublicRelease
mist=https://mist.science/data/tarballs_v1.2
fetch ELAIS-N1-HSCpipe-Phosphoros.fits 2835092160 "$vault/ELAIS-N1-HSCpipe-Phosphoros.fits" &
ela=$!
fetch COSMOS-HSCpipe-Phosphoros.fits 6799849920 "$vault/COSMOS-HSCpipe-Phosphoros.fits" &
cos=$!
fetch MIST_v1.2_vvcrit0.0_HSC.txz 89334308 "$mist/MIST_v1.2_vvcrit0.0_HSC.txz" &
model=$!
status=0
for job in "$ela" "$cos" "$model"; do
    wait "$job" || status=1
done
exit "$status"
