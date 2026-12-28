#!/usr/bin/env bash
# Verify the three images on a real GPU host.
#
# Each image runs a %test during its build, but a build sandbox has no GPU, so
# the one thing those tests cannot cover is the thing most likely to be wrong:
# whether CUDA actually works from inside the container on this machine.
# ThermoMPNN in particular has no CPU path at all -- upstream hard-codes
# device = "cuda" -- so its build test stops at loading the checkpoints.
#
#     scripts/check_containers.sh
#
# Scratch output goes to results/container_check/ and is overwritten each time.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source ./env.sh

SCRATCH="$RESULTS_DIR/container_check"
mkdir -p "$SCRATCH"

fail=0
check() { if "$@"; then echo "  PASS"; else echo "  FAIL"; fail=1; fi; }

echo "images"
for name in EVOGUIDE TMOL THERMOMPNN; do
    image_var="${name}_SIF"
    image="${!image_var}"
    if [[ -e "$image" ]]; then
        printf '  %-12s %-6s %s\n' "$name" "$(du -sh "$image" | cut -f1)" "$image"
    else
        echo "  $name: MISSING ($image)"; fail=1
    fi
done
((fail)) && { echo "run containers/build.sh first" >&2; exit 1; }

echo
echo "1. EvoGuide (CPU)"
check apptainer exec "$EVOGUIDE_SIF" evoguide-coevo --version

echo
echo "2. tmol: CUDA visible, score a real structure, mutate and minimize"
check apptainer exec "${GPU_RUN[@]}" --bind "$ROOT:$ROOT" "$TMOL_SIF" python - <<'PY'
import sys
import torch, tmol
from tmol import (beta2016_score_function, get_sequence, mutate_to_sequence,
                  pose_stack_from_file, run_cart_min)

print(f"  tmol {tmol.__version__}, torch {torch.__version__}")
if not torch.cuda.is_available():
    print("  no CUDA device inside the container.")
    print("  On WSL2 this usually means /usr/lib/wsl is not bound; env.sh's "
          "GPU_RUN handles that.")
    sys.exit(1)
print(f"  device: {torch.cuda.get_device_name(0)}")

pdb = "data/raw/tsuboyama_af/pdbs/AlphaFold_model_PDBs/2M0Y.pdb"
device = torch.device("cuda")
torch.manual_seed(11)
pose = pose_stack_from_file(pdb, device=device)
sequence = str(get_sequence(pose))
assert len(sequence) == 66, f"expected 66 residues, got {len(sequence)}"

sfxn = beta2016_score_function(device=device)
def total(p):
    m = run_cart_min(p, sfxn)
    return float(sfxn.render_whole_pose_scoring_module(m)(m.coords)
                 .detach().cpu().reshape(-1)[0])

wt = total(pose)
mutated = list(sequence); mutated[30] = "A"
single = total(mutate_to_sequence(pose, 0, "".join(mutated), sfxn, seed=11))
print(f"  WT {wt:.2f} REU, D31A {single:.2f} REU, ddG {single - wt:+.2f} REU")
assert -400 < wt < 0, f"implausible WT energy {wt}"
PY

echo
echo "3. ThermoMPNN-D: GPU inference on the shipped example"
check apptainer run "${GPU_RUN[@]}" --bind "$ROOT:$ROOT" "$THERMOMPNN_SIF" \
    --mode single --pdb /opt/ThermoMPNN-D/examples/pdbs/1VII.pdb \
    --threshold 100 --out "$SCRATCH/thermompnn_check"
if [[ -s "$SCRATCH/thermompnn_check.csv" ]]; then
    echo "  $(( $(wc -l < "$SCRATCH/thermompnn_check.csv") - 1 )) predictions written"
else
    echo "  FAIL: no output csv"; fail=1
fi

echo
if ((fail)); then
    echo "one or more checks FAILED"
    exit 1
fi
echo "all checks passed"
