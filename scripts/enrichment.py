"""Within-matrix top-tail enrichment, with a cross-fitted two-arm comparison."""

import csv

import numpy as np
from scipy.optimize import nnls
from scipy.stats import rankdata, spearmanr

from common import RESULTS_DIR, load_pairs, pair_label


def top_gain(scores, measured, k):
    cutoff = np.partition(scores, -k)[-k]
    above = scores > cutoff
    tied = scores == cutoff
    total = measured[above].sum() + (k - above.sum()) * measured[tied].mean()
    return total / k - measured.mean()


def ranks(values):
    return (rankdata(values) - (len(values) + 1) / 2) / len(values)


def main():
    pairs = load_pairs()
    if len(pairs) != 17:
        raise SystemExit("Run the full benchmark first")
    cells = np.load(RESULTS_DIR / "cells.npz")
    keys = [f"{p['pdb']}:{pair_label(p)}" for p in pairs]
    cols = [frozenset((p["match_col1"], p["match_col2"])) for p in pairs]
    truth = np.stack([cells[k + ":measured"] for k in keys])
    arms = {name: np.stack([cells[f"{k}:{name}"] for k in keys])
            for name in ("gremlin", "tmol", "thermompnn")}
    if truth.shape != (17, 361) or not np.isfinite([truth, *arms.values()]).all():
        raise ValueError("expected complete finite 17 x 361 scores")
    # Exclude ThermoMPNN from fitting because all domains occur in the train list.
    x = np.stack([np.stack([ranks(a), ranks(b)], axis=1)
                  for a, b in zip(arms["gremlin"], arms["tmol"])])
    y = np.stack([ranks(row) for row in truth])
    rows = []
    for i, p in enumerate(pairs):
        train = [j for j, q in enumerate(pairs)
                 if q["pdb"] != p["pdb"] and cols[j] != cols[i]]
        weights, _ = nnls(x[train].reshape(-1, 2), y[train].ravel())
        if not weights.any():
            raise ValueError(f"{keys[i]}: degenerate combination")
        predictions = {name: scores[i] for name, scores in arms.items()}
        predictions["crossfit"] = x[i] @ weights
        for name, scores in predictions.items():
            rows.append([p["pdb"], pair_label(p), name,
                         spearmanr(scores, truth[i]).statistic,
                         top_gain(scores, truth[i], 9), top_gain(scores, truth[i], 36)])
    with (RESULTS_DIR / "enrichment.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["pdb", "pair", "arm", "rho", "gain_top9", "gain_top36"])
        writer.writerows(rows)
    print("Mean per-matrix rho, top-9 and top-36 gains (kcal/mol)")
    for name in (*arms, "crossfit"):
        print(name, np.mean([r[3:] for r in rows if r[2] == name], axis=0))


if __name__ == "__main__":
    main()
