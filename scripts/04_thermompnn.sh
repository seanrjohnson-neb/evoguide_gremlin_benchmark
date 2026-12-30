#!/usr/bin/env bash
# Stage 04: the learned arm -- ThermoMPNN-D double-mutant ddG.
#
# ThermoMPNN-D has two double-mutant modes:
#   additive   the sum of its own two single-mutant predictions
#   epistatic  the real double-mutant model
# Their DIFFERENCE is a predicted coupling, and that is the direct structural
# analogue of GREMLIN's w[i,a,j,b]. Both modes are run on the same structure so
# the subtraction is exact.
#
#   --distance        CA-CA output cutoff: 21 A for FAMSA, 13 A for Pfam.
#   --threshold 100   keep every prediction, not just the stabilising ones
#                     (upstream's default of -0.5 would discard most cells).
#
#   scripts/04_thermompnn.sh [PDBID ...]      default: every domain in pairs.json

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source ./env.sh

PAIRS="$RESULTS_DIR/pairs.json"
RAW="$RESULTS_DIR/thermompnn/raw"

[[ -f "$PAIRS" ]] || { echo "missing $PAIRS -- run stage 03 first" >&2; exit 1; }
[[ -e "$THERMOMPNN_SIF" ]] || { echo "missing $THERMOMPNN_SIF -- run containers/build.sh" >&2; exit 1; }

if [[ $# -gt 0 ]]; then
    domains=("$@")
else
    # Every domain that has at least one benchmarked pair.
    domain_list=$(
        apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python -c '
import json, sys
pairs = json.load(open(sys.argv[1]))["pairs"]
for pdb in sorted({p["pdb"] for p in pairs}):
    print(pdb)
' "$PAIRS"
    )
    [[ -n "$domain_list" ]] || { echo "no selected domains" >&2; exit 1; }
    mapfile -t domains <<< "$domain_list"
fi

mkdir -p "$RAW"
PDBS="$DATA_DIR/raw/tsuboyama_af/pdbs/AlphaFold_model_PDBs"

for pdb in "${domains[@]}"; do
    for mode in additive epistatic; do
        out="$RAW/${pdb}_${mode}"
        if [[ -f "$out.csv" ]]; then
            echo "  $pdb $mode: cached"
            continue
        fi
        echo "  $pdb $mode: running"
        # ThermoMPNN takes under a minute per domain per mode -- on a GPU.
        # It has no CPU path at all: upstream hard-codes device = "cuda".
        apptainer run "${GPU_RUN[@]}" \
            --env TQDM_DISABLE=1 \
            --bind "$ROOT:$ROOT" \
            "$THERMOMPNN_SIF" \
                --mode "$mode" \
                --pdb "$PDBS/$pdb.pdb" \
                --chains A \
                --batch_size "$THERMOMPNN_BATCH_SIZE" \
                --threshold "$THERMOMPNN_THRESHOLD" \
                --distance "$THERMOMPNN_DISTANCE" \
                --out "$out.partial"
        mv "$out.partial.csv" "$out.csv"
    done
done

# Reduce the raw sweeps -- a few hundred thousand rows each -- to the cells the
# benchmark compares, and take the additive-minus-epistatic difference.
apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" \
    python scripts/04_extract_thermompnn.py "${domains[@]}"

echo "stage 04 complete"
