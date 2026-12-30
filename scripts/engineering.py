"""Retrospective stability outcomes for nine picks per measured SH3 pair."""

import csv
import json

import numpy as np
from scipy.stats import nhypergeom

from common import RESULTS_DIR, TS_ALPHABET, load_double_mutant_blocks, load_pairs, pair_label


def outcomes(improvement, scores):
    order = np.argsort(-scores)
    ranked = improvement[order]
    first = int(np.argmax(ranked))
    if scores[order[8]] == scores[order[9]] or np.count_nonzero(scores == scores[order[first]]) > 1:
        raise ValueError("ambiguous ranking at selection boundary or measured optimum")
    picks = ranked[:9]
    return [np.count_nonzero(picks > 0), np.count_nonzero(picks >= 0.5),
            int(picks.max() >= 0.5), picks.max(), int(first < 9), first + 1]


def random_outcomes(improvement):
    # In descending experimental order, count unselected cells before the first pick.
    n = len(improvement)
    best = np.sort(improvement)[::-1]
    weights = nhypergeom.pmf(np.arange(n), n, n - 9, 1)
    return [9 * np.mean(best > 0), 9 * np.mean(best >= 0.5),
            weights[best >= 0.5].sum(), weights @ best, 9 / n, (n + 1) / 2]


def main():
    pairs = load_pairs()
    blocks = load_double_mutant_blocks(value_column="dG")
    neural = json.loads((RESULTS_DIR / "thermompnn/couplings.json").read_text())
    cells = np.load(RESULTS_DIR / "cells.npz")
    rows = []
    for p in pairs:
        pdb, i, j = p["pdb"], p["pos1"], p["pos2"]
        label = pair_label(p)
        key = f"{pdb}:{label}:"
        matrix, = [m for a, x, b, y, m in blocks[pdb]
                   if (a, x, b, y) == (i, p["wt1"], j, p["wt2"])]
        index = TS_ALPHABET.index
        wt = matrix[index(p["wt1"]), index(p["wt2"])]
        labels = cells[key + "aa"]
        expected = {a + b for a in TS_ALPHABET if a != p["wt1"]
                    for b in TS_ALPHABET if b != p["wt2"]}
        if len(labels) != 361 or set(labels) != expected or not np.isfinite(matrix).all():
            raise ValueError(f"{key} incomplete measured grid or cell labels")
        delta = np.array([matrix[index(a), index(b)] - wt for a, b in labels])
        if np.count_nonzero(delta == delta.max()) != 1:
            raise ValueError(f"{key} measured optimum is not unique")
        energies = json.loads((RESULTS_DIR / f"tmol_energy/{pdb}.json").read_text())
        predictions = [neural[f"{pdb}:{i}{a}:{j}{b}" if i < j else f"{pdb}:{j}{b}:{i}{a}"]
                       for a, b in labels]
        arms = {name + "_coupling": cells[key + name]
                for name in ("gremlin", "tmol", "thermompnn")}
        arms["tmol_energy"] = np.array([energies["WT"] - energies[f"{i}{a}_{j}{b}"]
                                       for a, b in labels])
        for mode in ("additive", "epistatic"):
            arms["thermompnn_" + mode] = np.array([-r[mode] for r in predictions])
        if not np.isfinite(list(arms.values())).all():
            raise ValueError(f"{key} nonfinite scores")
        prefix = [pdb, label, delta.max()]
        rows.append(prefix + ["random", *random_outcomes(delta)])
        for name, scores in arms.items():
            rows.append(prefix + [name, *outcomes(delta, scores)])

    with (RESULTS_DIR / "engineering.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["pdb", "pair", "best_available_vs_wt", "arm", "positive_in_9",
                         "hits_ge_0.5_in_9", "any_ge_0.5_in_9", "best_of_9_vs_wt",
                         "optimum_in_9", "optimum_rank"])
        writer.writerows(rows)
    maxima = np.array([r[2] for r in rows if r[3] == "random"])
    print(f"{len(pairs)} pairs: {sum(maxima > 0)} with improvement, "
          f"{sum(maxima >= 0.5)} with >=0.5 kcal/mol improvement available")
    print("Arm: mean positive count, mean >=0.5 count, P(any >=0.5), "
          "mean best vs WT, P(optimum), median optimum rank")
    for name in sorted({r[3] for r in rows}):
        values = np.array([r[4:] for r in rows if r[3] == name])
        print(name, *np.round(values[:, :-1].mean(axis=0), 4), np.median(values[:, -1]))


if __name__ == "__main__":
    main()
