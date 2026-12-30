#!/usr/bin/env python
"""Stage 05: the energy-based arm -- Rosetta beta_nov2016 coupling with tmol.

For each benchmarked pair this scores four states per cell

    WT, the single mutant at position 1, the single mutant at position 2,
    and the double mutant

and takes the thermodynamic cycle

    coupling(a, b) = -[ E(ab) - E(a) - E(b) + E(WT) ]

with the sign flipped so that, like Tsuboyama's `thermo_dynamics`, positive
means *more stable than additive*. Energies are in Rosetta energy units, so
only the ranking within a pair is meaningful -- which is all Spearman uses.

Protocol, per structure:

    pose_stack_from_file  ->  mutate_to_sequence  ->  run_cart_min  ->  score

mutate_to_sequence rather than two mutate_residue calls: it repacks every
position whose identity differs from the target sequence in ONE packing run,
so a double mutant does not depend on which substitution was applied first.
Minimization is Cartesian with all atoms free; side chains relax but the rest
of the protein is not repacked. This samples a local minimum, not an ensemble.

NOTE ON DETERMINISM. tmol's packer is a simulated annealer, so this step is
stochastic in a way the published FINDINGS section 3j protocol (PyMOL's
lowest-strain rotamer) was not. Every call is seeded, and stage 07 measures the
run-to-run spread directly rather than assuming it is small.

Run inside tmol.sif:
    apptainer exec --nv tmol.sif python scripts/05_tmol_physics.py [PDBID ...]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    PDB_DIR,
    RESULTS_DIR,
    TS_ALPHABET,
    ensure_dir,
    load_pairs,
)

AF_DIR = PDB_DIR / "AlphaFold_model_PDBs"


def local_blocks(structure, pairs, length):
    coords = {}
    for line in structure.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            coords[int(line[22:26])] = [float(line[i:i+8]) for i in (30, 38, 46)]
    if set(coords) != set(range(1, length + 1)):
        raise ValueError(f"{structure}: expected one CA per construct position")
    xyz = np.array([coords[i+1] for i in range(length)])
    sites = sorted({p[key]-1 for p in pairs for key in ("pos1", "pos2")})
    distances = np.linalg.norm(xyz[:, None] - xyz[sites], axis=2)
    return np.flatnonzero(distances.min(axis=1) <= 8.0).tolist()


def mutant_names(pairs) -> dict:
    """{structure name: {position: mutant aa}} for everything one domain needs.

    Names are stable and filesystem-safe so the energy cache can be keyed on
    them: "WT", "31D" for a single, "31D_47T" for a double.
    """
    wanted = {"WT": {}}
    for p in pairs:
        p1, wt1, p2, wt2 = p["pos1"], p["wt1"], p["pos2"], p["wt2"]
        for a in TS_ALPHABET:
            if a != wt1:
                wanted[f"{p1}{a}"] = {p1: a}
            if a != wt2:
                wanted[f"{p2}{a}"] = {p2: a}
        for a in TS_ALPHABET:
            if a == wt1:
                continue
            for b in TS_ALPHABET:
                if b == wt2:
                    continue
                wanted[f"{p1}{a}_{p2}{b}"] = {p1: a, p2: b}
    return wanted


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("domains", nargs="*", help="PDB ids; default is all of them")
    ap.add_argument("--experiment", choices=("local", "baseline"),
                    help="timed run in a separate protocol/seed cache")
    ap.add_argument("--out-dir", default=None,
                    help="energy directory (default results/tmol_energy). "
                         "Stage 07 uses a second one for the replicate run.")
    ap.add_argument("--seed", type=int,
                    default=int(os.environ.get("TMOL_SEED", 11)),
                    help="packer seed")
    ap.add_argument("--device", default=None, help="cuda or cpu; default auto")
    ap.add_argument("--allow-cpu", action="store_true",
                    help="proceed without a GPU. Roughly 20x slower, so this "
                         "is an error by default rather than a warning: a "
                         "silent fall back to CPU would turn a four-hour run "
                         "into a week.")
    args = ap.parse_args()

    import torch
    if args.experiment == "local":
        # Pinned tmol 1.1: mutate_to_sequence skips unchanged neighbors.
        from tmol.pack._mutate import _mutate_blocks, _one2three
    from tmol import (
        beta2016_score_function,
        get_sequence,
        mutate_to_sequence,
        pose_stack_from_file,
        run_cart_min,
    )

    device = torch.device(
        args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    )
    print(f"tmol {getattr(__import__('tmol'), '__version__', '?')} on {device}, "
          f"seed {args.seed}")
    if device.type == "cpu" and not args.allow_cpu:
        raise SystemExit(
            "no GPU visible inside the container.\n"
            "  Pass the GPU flags from env.sh (GPU_RUN), which include --nv "
            "and, on WSL2,\n"
            "  a bind for /usr/lib/wsl where the CUDA driver library lives.\n"
            "  Override with --allow-cpu if you really mean to run on the CPU."
        )

    pairs_all = load_pairs(args.domains or None)
    if not pairs_all:
        raise SystemExit("no pairs selected -- run stage 03 first")
    if args.experiment:
        if args.out_dir or args.domains or len(pairs_all) != 17:
            ap.error("experiments require the full 17-pair run and automatic output paths")
        out_dir = ensure_dir(RESULTS_DIR / "sensitivity" / f"{args.experiment}_{args.seed}")
        snapshot = out_dir / "pairs.json"
        content = json.dumps(pairs_all, sort_keys=True)
        if snapshot.exists() and snapshot.read_text() != content:
            raise SystemExit(f"evaluation set changed: {snapshot}")
        snapshot.write_text(content)
    else:
        out_dir = ensure_dir(Path(args.out_dir) if args.out_dir
                             else RESULTS_DIR / "tmol_energy")
    domains = sorted({p["pdb"] for p in pairs_all})

    for pdb in domains:
        pairs = [p for p in pairs_all if p["pdb"] == pdb]
        dest = out_dir / f"{pdb}.json"
        energies = json.loads(dest.read_text()) if dest.exists() else {}

        structure = AF_DIR / f"{pdb}.pdb"
        if not structure.exists():
            raise SystemExit(f"missing {structure} -- run stage 00")

        torch.manual_seed(args.seed)
        wt_pose = pose_stack_from_file(str(structure), device=device)
        wt_sequence = get_sequence(wt_pose)
        if isinstance(wt_sequence, (list, tuple)):
            wt_sequence = wt_sequence[0]
        wt_sequence = str(wt_sequence)

        # The AlphaFold models are numbered exactly like the Tsuboyama
        # constructs, so block index = position - 1. Checked, not assumed:
        # a silent off-by-one here would mutate the wrong residue and still
        # produce perfectly plausible energies.
        for p in pairs:
            for pos, wt in ((p["pos1"], p["wt1"]), (p["pos2"], p["wt2"])):
                if not 1 <= pos <= len(wt_sequence):
                    raise SystemExit(
                        f"{pdb}: position {pos} outside the {len(wt_sequence)}-"
                        f"residue model"
                    )
                if wt_sequence[pos - 1] != wt:
                    raise SystemExit(
                        f"{pdb}: structure has {wt_sequence[pos - 1]}{pos}, "
                        f"the measurements say {wt}{pos}"
                    )

        sfxn = beta2016_score_function(device=device)
        blocks = local_blocks(structure, pairs, len(wt_sequence)) if args.experiment == "local" else []
        if blocks:
            print(f"  local packing: {len(blocks)} blocks")

        wanted = mutant_names(pairs)
        todo = [name for name in wanted if name not in energies]
        print(f"\n{pdb}: {len(wanted)} structures needed, {len(todo)} to score "
              f"({len(wt_sequence)} residues, {len(pairs)} pair(s))")

        start = time.time()
        for done, name in enumerate(sorted(todo), 1):
            substitutions = wanted[name]
            if blocks:
                identities = {i: _one2three(substitutions.get(i+1, wt_sequence[i]))
                              for i in blocks}
                pose = _mutate_blocks(wt_pose, 0, identities, sfxn, None, args.seed)
            elif substitutions:
                sequence = list(wt_sequence)
                for pos, aa in substitutions.items():
                    sequence[pos - 1] = aa
                # Use the same requested seed regardless of resume order.
                pose = mutate_to_sequence(
                    wt_pose, 0, "".join(sequence), sfxn, seed=args.seed
                )
            else:
                pose = wt_pose

            minimized = run_cart_min(pose, sfxn)
            # Rebuilt per structure: a mutation changes the block types, so a
            # scoring module rendered for one pose is not valid for another.
            scorer = sfxn.render_whole_pose_scoring_module(minimized)
            total = scorer(minimized.coords)
            energies[name] = float(total.detach().cpu().reshape(-1)[0])

            if not np.isfinite(energies[name]):
                raise SystemExit(f"{pdb} {name}: nonfinite tmol energy")
            if done % 50 == 0 or done == len(todo) or done == 1:
                elapsed = time.time() - start
                if args.experiment:
                    with (out_dir / "timing.csv").open("a") as log:
                        print(pdb, len(energies), elapsed, done, sep=",", file=log)
                partial = dest.with_suffix(".partial")
                partial.write_text(json.dumps(energies, sort_keys=True))
                partial.replace(dest)
                print(f"  {pdb}: {done}/{len(todo)}  "
                      f"{elapsed:.0f}s  {elapsed / done:.2f}s/structure",
                      flush=True)

        print(f"  {pdb}: {len(energies)} energies -> {dest}")

    print("\nstage 05 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
