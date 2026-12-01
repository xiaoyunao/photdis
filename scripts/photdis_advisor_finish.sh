#!/usr/bin/env bash
set -eo pipefail
project=/pscratch/sd/y/yunao/photdis_pipeline
workspace=/pscratch/sd/y/yunao/photdis_publication_20261201_code
dest=$project/data/advisor_comparison_20261201
source /global/common/software/desi/desi_environment.sh main >/dev/null
export PHOTDIS_DATA_ROOT=$project/data
export PYTHONPATH=$workspace/src:$workspace/scripts:$project/.deps:$project/.deps/v39_dust
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SLURM_CPUS_PER_TASK=10
cd "$workspace"
runner=scripts/photdis_advisor_perlmutter.sh

function series {
    local stage=$1
    shift
    local models=("$@")
    local start mid model pid log dc=0
    for ((start=0; start<${#models[@]}; start+=4)); do
        local group=()
        for ((mid=start; mid<start+4 && mid<${#models[@]}; mid++)); do
            model=${models[mid]}
            log="$dest/logs/$stage-$model.log"
            printf 'stage=%s model=%s job=%s\n' "$stage" "$model" "${SLURM_JOB_ID:-unknown}" >>"$log"
            bash "$runner" "$stage" "$model" >>"$log" 2>&1 &
            group+=("$!")
        done
        for pid in "${group[@]}"; do
            if ! wait "$pid"; then
                dc=1
            fi
        done
        if ((dc)); then
            return 1
        fi
    done
}

function await_file {
    local required=$1
    for ((attempt=0; attempt<120; attempt++)); do
        if [[ -s $required ]]; then
            return 0
        fi
        sleep 15
    done
    printf 'Missing stage receipt: %s\n' "$required" >&2
    return 1
}

if [[ ${1:-} == --review-helper ]]; then
    printf '%s\n' "${SLURM_JOB_ID:-unknown}" >"$dest/review_helper.ready"
    await_file "$dest/review_helper.enabled"
    mapfile -t additional < <(python -c 'import json,sys; print(*json.load(open(sys.argv[1]))["additional_models"],sep="\n")' "$dest/review_freeze.json")
    if [[ ! ${additional[0]:-} ]]; then
        additional=()
    fi
    series review W-C W-C1 W-C12 "${additional[@]}"
    for role in fixed_review_fields fixed_review_clusters; do
        for arm in C M CM; do
            await_file "$dest/predictions/$role/$arm.json"
        done
    done
    series review C-K3 CM-K3 C-K4 CM-K4
    printf '%s\n' "${SLURM_JOB_ID:-unknown}" >"$dest/review_helper.complete"
    exit 0
fi

if [[ ! -r $dest/review_freeze.json ]]; then
    mapfile -t extra < <(python -c 'import json,sys; print(*json.load(open(sys.argv[1]))["additional_models"],sep="\n")' "$dest/decision.json")
    if [[ ${extra[0]:-} ]]; then
        series extensions "${extra[@]}"
    fi
    bash "$runner" score freeze >"$dest/logs/freeze.log" 2>&1
fi
mapfile -t all < <(python -c 'import json,sys; print(*json.load(open(sys.argv[1]))["models"],sep="\n")' "$dest/review_freeze.json")
# Evaluate nominal supports before any training-stress diagnostic requests.
[[ ${all[0]} == C && ${all[1]} == M && ${all[2]} == CM ]]
if [[ -s $dest/review_helper.ready ]]; then
    cp "$dest/review_helper.ready" "$dest/review_helper.enabled"
    series review C M CM CME C-K1 CM-K1 C-K2 CM-K2
    await_file "$dest/review_helper.complete"
else
    series review "${all[@]}"
fi
bash "$runner" score delivery >"$dest/logs/delivery.log" 2>&1
wise=( )
if python - "$dest/statistics/fixed_review_fields/global_scores.json" <<'PY'
import json,sys
r=json.load(open(sys.argv[1]))
valid=[x for x in r if x["selection"]=="Q12" and x["contrast"] in ("W-C1-W-C","W-C12-W-C","W-C12-W-C1")]
sys.exit(not any(x.get("global_high95",1)<0 or x.get("global_low95",-1)>0 for x in valid))
PY
then
    wise=( --wise )
fi
python scripts/photdis_advisor_figures.py "$dest" "$dest/figures" "${wise[@]}" >"$dest/logs/figures.log" 2>&1
