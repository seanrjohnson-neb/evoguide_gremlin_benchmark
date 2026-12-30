#!/usr/bin/env python
"""Stage 06: the head-to-head.

Three predictors of the same quantity -- the thermodynamic coupling between two
residues -- scored on exactly the same cells of the same measured 20x20
matrices:

  GREMLIN      w[i, a, j, b] from the MSA alone (no structure)
  ThermoMPNN-D additive minus epistatic ddG (learned, from the structure)
  tmol         the beta_nov2016 energy cycle (energy-based, from the structure)

Double-centre all matrices on the same 19x19 double substitutions.

Preserve the earlier mixed-gauge scores separately for historical comparison.

Run inside evoguide.sif.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    FAMSA,
    GR_ALPHABET,
    RESULTS_DIR,
    TS_ALPHABET,
    load_pairs,
    load_single_mutant_ddg,
    pair_label,
    thermompnn_coupling,
    zero_sum,
)
from compare_to_published import PUBLISHED, read as read_published

NPZ = RESULTS_DIR / "evoguide" / "data" / "gremlin_couplings.npz"
TMPNN_JSON = RESULTS_DIR / "thermompnn" / "couplings.json"
TMOL_DIR = RESULTS_DIR / "tmol_energy"
OUT_CSV = RESULTS_DIR / "three_way_comparison.csv"
LEGACY_CSV = RESULTS_DIR / "legacy_comparison.csv"
OUT_CELLS = RESULTS_DIR / "cells.npz"

PREDICTORS = ("gremlin", "thermompnn", "tmol")


def paired_summary(rows, groups, unit: str) -> None:
    unique = sorted(set(groups))
    print(f"\n  paired differences: {len(unique)} {unit} (exploratory)")
    for x, y in (("gremlin", "thermompnn"), ("gremlin", "tmol"),
                 ("thermompnn", "tmol")):
        d = np.array([np.mean([r[x] - r[y] for r, g in zip(rows, groups) if g == group])
                      for group in unique])
        test = ""
        if len(d) > 5 and np.any(d):
            test = f", Wilcoxon p = {wilcoxon(d).pvalue:.3g}"
        print(f"    {x} - {y}: mean {d.mean():+.3f}{test}")


def load_gremlin():
    """The coupling tensor, double-centred per position pair, plus a column map."""
    if not NPZ.exists():
        raise SystemExit(f"missing {NPZ} -- run stage 02 first")
    z = np.load(NPZ, allow_pickle=False)
    w = z["scores"].astype(np.float64)
    # Zero-sum gauge for every (i, j) block at once.
    w = (w - w.mean(1, keepdims=True) - w.mean(3, keepdims=True)
         + w.mean((1, 3), keepdims=True))
    # msa_pos indexes the input MSA, including columns where the reference gaps.
    column_of = {int(c): k for k, c in enumerate(z["msa_pos"])}
    assert str(z["alphabet"]) == GR_ALPHABET, str(z["alphabet"])
    return w, column_of


def load_tmol():
    out = {}
    if TMOL_DIR.exists():
        for path in sorted(TMOL_DIR.glob("*.json")):
            out[path.stem] = json.loads(path.read_text())
    return out


def control_single_mutants(tmol_energies, thermompnn, pairs) -> None:
    """Both structural predictors must be good at single mutants.

    This is what makes the pairwise result interpretable: if a predictor were
    simply broken, or the position mapping were wrong, it would fail here too.
    The expected sign is NEGATIVE, because a predicted ddG is lower when more
    stable while Tsuboyama's ddg is higher when more stable.
    """
    measured = load_single_mutant_ddg()

    # tmol: E(mutant) - E(WT) at each benchmarked position.
    rhos = []
    for pdb, energies in sorted(tmol_energies.items()):
        if "WT" not in energies:
            continue
        positions = {}
        for p in pairs:
            if p["pdb"] != pdb:
                continue
            positions[p["pos1"]] = p["wt1"]
            positions[p["pos2"]] = p["wt2"]
        for pos in sorted(positions):
            profile = {aa: energies[f"{pos}{aa}"] - energies["WT"]
                       for aa in TS_ALPHABET if f"{pos}{aa}" in energies}
            truth = measured.get((f"{pdb}.pdb", pos), {})
            usable = [aa for aa in profile
                      if aa in truth and np.isfinite(truth[aa])]
            if len(usable) < 15:
                continue
            rhos.append(spearmanr([profile[aa] for aa in usable],
                                  [truth[aa] for aa in usable]).statistic)
    if rhos:
        print(f"  tmol single-mutant ddG vs measured:        "
              f"{len(rhos):2d} profiles, median rho {np.median(rhos):+.3f}")

    # ThermoMPNN: the additive mode is by definition single(a) + single(b), so
    # averaging over the partner recovers single(a) up to an additive constant,
    # which Spearman does not see.
    rhos = []
    for p in pairs:
        for pos, partner in ((p["pos1"], p["pos2"]), (p["pos2"], p["pos1"])):
            profile = {}
            for aa in TS_ALPHABET:
                values = []
                for other in TS_ALPHABET:
                    lo, hi = (pos, aa), (partner, other)
                    if pos > partner:
                        lo, hi = hi, lo
                    key = f"{p['pdb']}:{lo[0]}{lo[1]}:{hi[0]}{hi[1]}"
                    if key in thermompnn:
                        values.append(thermompnn[key]["additive"])
                if values:
                    profile[aa] = float(np.mean(values))
            truth = measured.get((f"{p['pdb']}.pdb", pos), {})
            usable = [aa for aa in profile
                      if aa in truth and np.isfinite(truth[aa])]
            if len(usable) < 15:
                continue
            rhos.append(spearmanr([profile[aa] for aa in usable],
                                  [truth[aa] for aa in usable]).statistic)
    if rhos:
        print(f"  ThermoMPNN single-mutant ddG vs measured:  "
              f"{len(rhos):2d} profiles, median rho {np.median(rhos):+.3f}")
    print("  (negative is the correct sign: a predicted ddG is lower when more "
          "stable,\n   Tsuboyama's ddg is higher when more stable)")


def main() -> int:
    pairs = load_pairs()
    w, column_of = load_gremlin()

    if not TMPNN_JSON.exists():
        raise SystemExit(f"missing {TMPNN_JSON} -- run stage 04 first")
    thermompnn = json.loads(TMPNN_JSON.read_text())
    tmol_energies = load_tmol()
    if not tmol_energies:
        raise SystemExit(f"no energies in {TMOL_DIR} -- run stage 05 first")

    print("CONTROLS -- single mutants")
    control_single_mutants(tmol_energies, thermompnn, pairs)

    print("\nPER PAIR -- Spearman against the measured coupling")
    rows, legacy_rows, aligned_pairs, cells = [], [], [], {}
    for p in pairs:
        pdb, p1, wt1, p2, wt2 = p["pdb"], p["pos1"], p["wt1"], p["pos2"], p["wt2"]
        label = pair_label(p)
        energies = tmol_energies.get(pdb)
        if not energies or "WT" not in energies:
            raise SystemExit(f"{pdb} {label}: missing tmol energies; run stage 05")

        c1 = column_of.get(p["match_col1"])
        c2 = column_of.get(p["match_col2"])
        if c1 is None or c2 is None:
            raise SystemExit(f"{pdb} {label}: MSA column "
                             f"{p['match_col1'] if c1 is None else p['match_col2']} "
                             "not in the fitted model")

        measured = np.array(
            [[np.nan if v is None else v for v in row] for row in p["coupling"]],
            dtype=np.float64,
        )
        if measured.shape != (20, 20) or not np.isfinite(measured).all():
            raise SystemExit(f"{pdb} {label}: incomplete measurement; rerun stage 03")
        measured_z = zero_sum(measured)

        meas, grem, tmpnn, phys, strain, labels = [], [], [], [], [], []
        for ia, a in enumerate(TS_ALPHABET):
            if a == wt1:
                continue
            for ib, b in enumerate(TS_ALPHABET):
                if b == wt2:
                    continue
                lo, hi = (p1, a), (p2, b)
                if p1 > p2:
                    lo, hi = hi, lo
                key = f"{pdb}:{lo[0]}{lo[1]}:{hi[0]}{hi[1]}"
                if key not in thermompnn:
                    continue
                needed = (f"{p1}{a}_{p2}{b}", f"{p1}{a}", f"{p2}{b}", "WT")
                if not all(n in energies for n in needed):
                    continue
                e_ab, e_a, e_b, e_wt = (energies[n] for n in needed)

                meas.append(measured_z[ia, ib])
                grem.append(w[c1, GR_ALPHABET.index(a), c2, GR_ALPHABET.index(b)])
                # Old caches stored the opposite sign in the derived field.
                pred = thermompnn[key]
                tmpnn.append(thermompnn_coupling(pred["additive"], pred["epistatic"]))
                # Sign flipped so that positive means more stable than additive,
                # matching the measured convention.
                phys.append(-(e_ab - e_a - e_b + e_wt))
                # How strained the double mutant itself is, for stage 07's
                # "is the physics signal just steric clash?" control.
                strain.append(e_ab - e_wt)
                labels.append(f"{a}{b}")

        if len(meas) != 361:
            raise SystemExit(f"{pdb} {label}: {len(meas)}/361 cells; check stages 04 and 05")

        meas = np.array(meas)
        values = {"gremlin": np.array(grem),
                  "thermompnn": np.array(tmpnn),
                  "tmol": np.array(phys)}
        row = {"pdb": pdb, "pair": label, "n": len(meas)}
        legacy = row.copy()
        for name, scores in values.items():
            if not np.isfinite(scores).all():
                raise SystemExit(f"{pdb} {label}: non-finite {name} prediction")
            historical = -scores if name == "thermompnn" else scores
            legacy[name] = float(spearmanr(historical, meas).statistic)
        legacy_rows.append(legacy)

        meas = zero_sum(meas.reshape(19, 19)).ravel()
        values = {name: zero_sum(scores.reshape(19, 19)).ravel()
                  for name, scores in values.items()}
        for name in PREDICTORS:
            row[name] = float(spearmanr(values[name], meas).statistic)
        rows.append(row)
        aligned_pairs.append(tuple(sorted((p["match_col1"], p["match_col2"]))))
        cells[f"{pdb}:{label}:measured"] = meas
        cells[f"{pdb}:{label}:strain"] = np.array(strain)
        cells[f"{pdb}:{label}:aa"] = np.array(labels)
        for name in PREDICTORS:
            cells[f"{pdb}:{label}:{name}"] = values[name]

        print(f"   {pdb} {label}: n={len(meas):3d}  "
              + "  ".join(f"{n} {row[n]:+.3f}" for n in PREDICTORS))

    if not rows:
        raise SystemExit("nothing comparable -- are stages 04 and 05 complete?")

    header = ["pdb", "pair", "n", *PREDICTORS]
    outputs = [(OUT_CSV, rows)]
    if not FAMSA:
        outputs.append((LEGACY_CSV, legacy_rows))
    for path, records in outputs:
        with open(path, "w") as fh:
            fh.write(",".join(header) + "\n")
            for row in records:
                fh.write(",".join(str(row[k]) for k in header) + "\n")
    np.savez_compressed(OUT_CELLS, **cells)

    if FAMSA and len(rows) > 1:
        original = read_published(PUBLISHED)
        shared = [r for r in rows if (r["pdb"], r["pair"]) in original]
        added = [r for r in rows if (r["pdb"], r["pair"]) not in original]
        if len(shared) != 17 or len(added) != 35:
            raise SystemExit("expected 17 original and 35 additional pairs")
        with (RESULTS_DIR / "strata.csv").open("w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["subset", "predictor", "matrices", "median", "mean", "positive"])
            for subset, group in (("original", shared), ("additional", added), ("all", rows)):
                for name in PREDICTORS:
                    rho = np.array([r[name] for r in group])
                    writer.writerow([subset, name, len(group), np.median(rho),
                                     rho.mean(), (rho > 0).sum()])

    print(f"\n=== {len(rows)} matrices across "
          f"{len({r['pdb'] for r in rows})} SH3 domains ===")
    print(f"  {'predictor':<12} {'median':>8} {'mean':>8} {'positive':>10} "
          f"{'Wilcoxon p':>12}")
    for name in PREDICTORS:
        a = np.array([r[name] for r in rows])
        p_value = wilcoxon(a).pvalue if len(a) > 5 else float("nan")
        print(f"  {name:<12} {np.median(a):+8.3f} {a.mean():+8.3f} "
              f"{str(int((a > 0).sum())) + '/' + str(len(a)):>10} "
              f"{p_value:12.2g}")

    paired_summary(rows, list(range(len(rows))), "matrices")
    paired_summary(rows, [r["pdb"] for r in rows], "domains")
    paired_summary(rows, aligned_pairs, "aligned position pairs")

    print(f"\n-> {OUT_CSV}\n-> {OUT_CELLS}")
    print("\nstage 06 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
