#!/usr/bin/env bash
# Reproduce the SH3 coupling benchmark end to end.
#
#   ./run.sh --quick            one pair, ~30 minutes   (the default)
#   ./run.sh --full             all 52 FAMSA pairs
#   ./run.sh --pfam --full      historical 17-pair benchmark
#   ./run.sh --stage 05         one stage, quick scope
#   ./run.sh --full --stage 05
#
# Options:
#   --rebuild-msa   rebuild the alignment from Pfam instead of using the
#                   vendored copy (see README: Pfam releases drift)
#   --no-replicate  skip the physics replicate run that stage 07 needs
#
# Every stage is idempotent: it skips work whose output is already there, so an
# interrupted run can simply be started again.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ./env.sh

SCOPE=quick
ONLY_STAGE=""
export SH3_ALIGNMENT=famsa
REBUILD_MSA=0
REPLICATE=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --quick) SCOPE=quick; shift ;;
        --full) SCOPE=full; shift ;;
        --stage) ONLY_STAGE="$2"; shift 2 ;;
        --pfam) SH3_ALIGNMENT=pfam; shift ;;
        --rebuild-msa) SH3_ALIGNMENT=pfam; REBUILD_MSA=1; shift ;;
        --no-replicate) REPLICATE=0; shift ;;
        -h|--help) sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

export SH3_SCOPE="$SCOPE"
if [[ "$SH3_ALIGNMENT" != pfam || "$SCOPE" != full ]]; then
    export RESULTS_DIR="$RESULTS_DIR/${SH3_ALIGNMENT}_${SCOPE}"
fi

for sif in "$EVOGUIDE_SIF" "$TMOL_SIF" "$THERMOMPNN_SIF"; do
    [[ -e "$sif" ]] || {
        echo "missing $(basename "$sif") -- run containers/build.sh first" >&2
        exit 1
    }
done

EG=(apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python)
TMOL=(apptainer exec "${GPU_RUN[@]}" --bind "$ROOT:$ROOT" "$TMOL_SIF" python)

want() { [[ -z "$ONLY_STAGE" || "$ONLY_STAGE" == "$1" || "$ONLY_STAGE" == "${1#0}" ]]; }

banner() { printf '\n==================== stage %s: %s ====================\n' "$1" "$2"; }

echo "alignment: $SH3_ALIGNMENT, scope: $SCOPE, results: $RESULTS_DIR"

if want 00; then
    banner 00 "fetch and verify the input data"
    extra=(); ((REBUILD_MSA)) && extra=(--rebuild-msa)
    "${EG[@]}" scripts/00_fetch_data.py "${extra[@]}"
fi

if want 01; then
    banner 01 "build the SH3 alignment and the column maps"
    extra=(); ((REBUILD_MSA)) && extra=(--rebuild-msa)
    "${EG[@]}" scripts/01_build_msa.py "${extra[@]}"
fi

if want 02; then
    banner 02 "fit GREMLIN with EvoGuide"
    scripts/02_gremlin.sh
fi

if want 03; then
    banner 03 "select the benchmarked pairs"
    "${EG[@]}" scripts/03_select_pairs.py
fi

if want 04; then
    banner 04 "ThermoMPNN-D, the learned arm"
    scripts/04_thermompnn.sh
fi

if want 05; then
    banner 05 "tmol, the energy-based arm"
    "${TMOL[@]}" scripts/05_tmol_physics.py
    if ((REPLICATE)); then
        echo
        echo "--- replicate run on $QUICK_DOMAIN, for the stage 07 noise control ---"
        "${TMOL[@]}" scripts/05_tmol_physics.py "$QUICK_DOMAIN" \
            --seed 29 --out-dir "$RESULTS_DIR/tmol_energy_seed29"
    fi
fi

if want 06; then
    banner 06 "the three-way comparison"
    "${EG[@]}" scripts/06_compare.py
fi

if want 07; then
    banner 07 "controls"
    "${EG[@]}" scripts/07_controls.py
    if [[ "$SCOPE" == full ]]; then
        "${EG[@]}" scripts/engineering.py
        "${EG[@]}" scripts/enrichment.py
    fi
fi

if [[ -z "$ONLY_STAGE" && "$SH3_ALIGNMENT" == pfam && "$SCOPE" == full ]]; then
    banner "--" "compare against the published numbers"
    "${EG[@]}" scripts/compare_to_published.py
fi

echo
echo "done. results in $RESULTS_DIR"
