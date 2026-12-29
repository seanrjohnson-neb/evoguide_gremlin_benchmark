#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source ./env.sh
for protocol in local baseline; do
    for seed in 11 29; do
        apptainer exec "${GPU_RUN[@]}" --bind "$ROOT:$ROOT" "$TMOL_SIF" \
            python -u scripts/05_tmol_physics.py --experiment "$protocol" --seed "$seed"
    done
done
apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python scripts/repacking_summary.py
