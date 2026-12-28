#!/usr/bin/env python
"""Stage 07: the controls that decide whether stage 06 means anything.

1. REPLICATE NOISE. tmol's packer is a simulated annealer, so the physics arm
   is stochastic in a way the published protocol was not. Scoring one domain
   twice, independently, and propagating through the four-energy cycle says how
   much of the physics column is real. The number that matters is the coupling
   replicate SD as a fraction of the coupling spread within a run: in FINDINGS
   section 3j, `minimize` on PyMOL rotamers managed 6.3% and was usable, while
   stochastic FastRelax reached 88% and was not.

2. STRAIN TRIM. The obvious objection to fixed-backbone minimization is that it
   only detects "these two side chains collide". Re-scoring after dropping the
   most strained double mutants answers it. In section 3j the physics signal
   survived the trim -- so it is not a clash artefact -- and GREMLIN got
   monotonically stronger, which is the opposite of what a steric explanation
   predicts.

3. TRIVIAL BASELINES. Charge complementarity, hydrophobicity, and two measures
   of size: the things an engineer would reach for before running anything.
   Only charge is a real competitor, so GREMLIN's partial correlation
   controlling for charge is reported too.

Run inside evoguide.sif.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS_DIR, load_pairs, pair_label  # noqa: E402

CELLS = RESULTS_DIR / "cells.npz"
TMOL_A = RESULTS_DIR / "tmol_energy"
TMOL_B = RESULTS_DIR / "tmol_energy_rep2"

# Kyte-Doolittle hydropathy.
HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
# Side-chain volume, cubic angstroms (Zamyatnin 1972).
VOLUME = {
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8,
    "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6,
    "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8,
    "Y": 193.6, "V": 140.0,
}
CHARGE = {aa: 0.0 for aa in HYDROPATHY}
CHARGE.update({"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.5})


def summarise(name, rhos, width=34) -> None:
    a = np.array(rhos, dtype=float)
    p_value = wilcoxon(a).pvalue if len(a) > 5 else float("nan")
    print(f"  {name:<{width}} {np.median(a):+7.3f}  "
          f"{str(int((a > 0).sum())) + '/' + str(len(a)):>7}  {p_value:10.2g}")


def partial_spearman(x, y, z) -> float:
    """Spearman correlation of x and y with the effect of z removed.

    Rank-transform all three, then take the correlation of the residuals of x
    and y after regressing each on z.
    """
    rx, ry, rz = (rankdata(v).astype(float) for v in (x, y, z))
    rz = rz - rz.mean()
    if not np.any(rz):
        return float(np.corrcoef(rx, ry)[0, 1])
    def residual(r):
        r = r - r.mean()
        return r - rz * (r @ rz) / (rz @ rz)
    a, b = residual(rx), residual(ry)
    denom = np.sqrt((a @ a) * (b @ b))
    return float((a @ b) / denom) if denom else float("nan")


def replicate_noise() -> None:
    print("\n1. REPLICATE NOISE in the physics arm")
    if not TMOL_B.exists() or not any(TMOL_B.glob("*.json")):
        print(f"   skipped: no replicate run in {TMOL_B}.")
        print("   Produce one with:")
        print("     apptainer exec --nv containers/tmol.sif python \\")
        print("       scripts/05_tmol_physics.py 2M0Y --out-dir results/tmol_energy_rep2")
        return

    pairs = load_pairs()
    per_structure, per_coupling = [], []
    for path in sorted(TMOL_B.glob("*.json")):
        pdb = path.stem
        b = json.loads(path.read_text())
        a_path = TMOL_A / f"{pdb}.json"
        if not a_path.exists():
            continue
        a = json.loads(a_path.read_text())
        shared = sorted(set(a) & set(b))
        if len(shared) < 50:
            continue
        va, vb = np.array([a[k] for k in shared]), np.array([b[k] for k in shared])
        # Two independent runs, so the difference has sqrt(2) times the SD of
        # one run: divide to get the per-run figure.
        per_structure.append(va - vb)

        for p in (x for x in pairs if x["pdb"] == pdb):
            p1, wt1, p2, wt2 = p["pos1"], p["wt1"], p["pos2"], p["wt2"]
            ca, cb = [], []
            for x in "QENHDRKTSAGMCLVIWYFP":
                if x == wt1:
                    continue
                for y in "QENHDRKTSAGMCLVIWYFP":
                    if y == wt2:
                        continue
                    need = (f"{p1}{x}_{p2}{y}", f"{p1}{x}", f"{p2}{y}", "WT")
                    if not all(n in a and n in b for n in need):
                        continue
                    cycle = lambda e: -(e[need[0]] - e[need[1]]
                                        - e[need[2]] + e[need[3]])  # noqa: E731
                    ca.append(cycle(a))
                    cb.append(cycle(b))
            if len(ca) < 100:
                continue
            ca, cb = np.array(ca), np.array(cb)
            sd = float(np.std(ca - cb) / np.sqrt(2))
            spread = float(np.std(ca))
            per_coupling.append({
                "pdb": pdb, "pair": pair_label(p), "n": len(ca),
                "sd": sd, "spread": spread,
                "frac": sd / spread if spread else float("nan"),
                "pearson": float(np.corrcoef(ca, cb)[0, 1]),
            })

    if per_structure:
        all_diff = np.concatenate(per_structure)
        print(f"   per-structure replicate SD: "
              f"{all_diff.std() / np.sqrt(2):.3f} REU, "
              f"max |delta| {np.abs(all_diff).max():.2f} REU "
              f"({len(all_diff)} structures)")
    for row in per_coupling:
        verdict = "usable" if row["frac"] < 0.10 else "TOO NOISY"
        print(f"   {row['pdb']} {row['pair']}: n={row['n']}  "
              f"coupling SD {row['sd']:.3f} REU = {row['frac']:.1%} of the "
              f"{row['spread']:.2f} REU spread, replicate Pearson "
              f"{row['pearson']:+.3f}  [{verdict}]")
    if per_coupling:
        worst = max(r["frac"] for r in per_coupling)
        print(f"\n   Worst coupling replicate SD: {worst:.1%} of spread "
              f"(FINDINGS 3j: 6.3% for the deterministic protocol, 88% for "
              f"one that was\n   rejected as unusable).")
        if worst >= 0.10:
            print("   WARNING: above 10%. The packer step is adding enough "
                  "noise that the physics\n   column of stage 06 should be "
                  "read as a lower bound, not as a measurement.")


def strain_trim(cells, keys) -> None:
    print("\n2. STRAIN TRIM -- is the physics signal just steric clash?")
    print(f"  {'cells kept':<34} {'median':>7}  {'positive':>7}  {'Wilcoxon p':>10}")
    for fraction in (1.0, 0.90, 0.75, 0.50):
        for predictor in ("tmol", "gremlin"):
            rhos = []
            for key in keys:
                measured = cells[f"{key}:measured"]
                strain = cells[f"{key}:strain"]
                values = cells[f"{key}:{predictor}"]
                n = max(30, int(round(fraction * len(strain))))
                keep = np.argsort(strain, kind="stable")[:n]
                rhos.append(spearmanr(values[keep], measured[keep]).statistic)
            label = ("all cells" if fraction == 1.0
                     else f"least-strained {fraction:.0%}")
            summarise(f"{label}, {predictor}", rhos)


def trivial_baselines(cells, keys) -> None:
    print("\n3. TRIVIAL BASELINES -- is the MSA signal just physicochemistry?")
    print(f"  {'predictor':<34} {'median':>7}  {'positive':>7}  {'Wilcoxon p':>10}")

    def pairwise(key, fn):
        return np.array([fn(a[0], a[1]) for a in cells[f"{key}:aa"]])

    baselines = {
        "GREMLIN coupling": None,
        "charge complementarity": lambda a, b: -CHARGE[a] * CHARGE[b],
        "hydrophobicity product": lambda a, b: HYDROPATHY[a] * HYDROPATHY[b],
        "total volume": lambda a, b: -(VOLUME[a] + VOLUME[b]),
        "volume match": lambda a, b: -abs(VOLUME[a] - VOLUME[b]),
    }
    for name, fn in baselines.items():
        rhos = []
        for key in keys:
            measured = cells[f"{key}:measured"]
            values = cells[f"{key}:gremlin"] if fn is None else pairwise(key, fn)
            rhos.append(spearmanr(values, measured).statistic)
        summarise(name, rhos)

    partials, overlap = [], []
    for key in keys:
        measured = cells[f"{key}:measured"]
        gremlin = cells[f"{key}:gremlin"]
        charge = pairwise(key, baselines["charge complementarity"])
        partials.append(partial_spearman(gremlin, measured, charge))
        overlap.append(spearmanr(gremlin, charge).statistic)
    summarise("GREMLIN | charge (partial)", partials)
    print(f"  {'GREMLIN vs charge (overlap)':<34} "
          f"{np.median(overlap):+7.3f}")


def main() -> int:
    if not CELLS.exists():
        raise SystemExit(f"missing {CELLS} -- run stage 06 first")
    cells = np.load(CELLS, allow_pickle=False)
    keys = sorted({k.rsplit(":", 1)[0] for k in cells.files})
    print(f"{len(keys)} matrices from {CELLS}")

    replicate_noise()
    strain_trim(cells, keys)
    trivial_baselines(cells, keys)

    print("\nstage 07 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
