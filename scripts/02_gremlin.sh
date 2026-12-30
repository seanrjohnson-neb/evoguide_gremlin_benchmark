#!/usr/bin/env bash
# Stage 02: fit GREMLIN to the SH3 alignment with the released EvoGuide CLI.
#
# This is the MSA arm. It runs entirely through evoguide-coevo's public command
# line -- no EvoGuide internals are imported anywhere in this repository -- and
# the only output the benchmark consumes is the coupling tensor the CLI always
# writes to <outdir>/data/gremlin_couplings.npz.
#
# The parameters are the ones FINDINGS sections 3i and 3j used:
#   --eff-cutoff 0.8   reweight sequences at 80% identity
#   --opt-iter 100     100 full-batch Adam iterations
#   --min-sep 0        score every pair, including sequence neighbours
#   --no-filter-on-ref all modelled columns, not just the reference's
#
# FAMSA has 24 modeled columns with gaps in the first sequence.
#
# GREMLIN as EvoGuide ships it is deterministic: the optimizer is full-batch,
# V is initialised from pseudocounts and W from zeros, and the only call to a
# random number generator is on a mini-batch path this run never takes.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source ./env.sh

MSA="$DATA_DIR/msa/sh3_40k.fasta"
gap=0.5
if [[ "${SH3_ALIGNMENT:-pfam}" == famsa ]]; then
    MSA="$DATA_DIR/msa/SH3_FAMSA_alignment.fasta"
    gap=0.6
fi
OUT="$RESULTS_DIR/evoguide"
NPZ="$OUT/data/gremlin_couplings.npz"

[[ -f "$MSA" ]] || { echo "missing $MSA -- run stage 01 first" >&2; exit 1; }
[[ -e "$EVOGUIDE_SIF" ]] || { echo "missing $EVOGUIDE_SIF -- run containers/build.sh" >&2; exit 1; }

if [[ -f "$NPZ" ]]; then
    echo "stage 02: $NPZ exists, skipping the fit (delete $OUT to refit)"
else
    mkdir -p "$RESULTS_DIR"
    echo "stage 02: fitting GREMLIN ($(grep -c '^>' "$MSA") sequences)"
    apptainer exec \
        --bind "$ROOT:$ROOT" \
        --env OMP_NUM_THREADS=6,OPENBLAS_NUM_THREADS=6 \
        "$EVOGUIDE_SIF" \
        evoguide-coevo "$MSA" \
            --outdir "$OUT" \
            --gap-cutoff "$gap" \
            --eff-cutoff "$GREMLIN_EFF_CUTOFF" \
            --opt-iter "$GREMLIN_OPT_ITER" \
            --min-sep "$GREMLIN_MIN_SEP" \
            --no-filter-on-ref \
            --couplings none
    [[ -f "$NPZ" ]] || { echo "evoguide-coevo did not write $NPZ" >&2; exit 1; }
fi

# Report what came out, and fail loudly on a shape nothing downstream expects.
apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python - "$NPZ" <<'PY'
import os
import sys
import numpy as np

z = np.load(sys.argv[1], allow_pickle=False)
scores = z["scores"]
msa_pos = z["msa_pos"]
alphabet = str(z["alphabet"])

L = scores.shape[0]
assert scores.shape == (L, 20, L, 20), scores.shape
assert len(msa_pos) == L, (len(msa_pos), L)
assert alphabet == "ARNDCQEGHILKMFPSTWYV", alphabet
if os.environ.get("SH3_ALIGNMENT") == "famsa":
    gaps = z["ref_pos"] == 0
    if L != 78 or gaps.sum() != 24 or not np.all(z["ref_aa"][gaps] == "-"):
        raise SystemExit("Expected 78 columns including 24 reference gaps; check image and cached fit")

print(f"  coupling tensor {scores.shape}, alphabet {alphabet}")
print(f"  modelled MSA columns (1-based): {msa_pos.min()}..{msa_pos.max()}, "
      f"{L} of {msa_pos.max()}")
dropped = sorted(set(range(1, int(msa_pos.max()) + 1)) - set(int(x) for x in msa_pos))
if dropped and len(dropped) <= 20:
    print(f"  columns dropped by --gap-cutoff: {dropped}")
print(f"  z-score normalisation: mean {float(z['mean']):+.5f}, sd {float(z['std']):.5f}")
print("  (the tensor is z-scored; that is a single global affine map, so the "
      "zero-sum\n   gauge projection and every Spearman downstream are unaffected)")
PY

echo "stage 02 complete"
