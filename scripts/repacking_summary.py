"""Compare complete, matched two-seed experiments without pooling protocols."""

import csv
import json

import numpy as np
from scipy.stats import spearmanr

from common import RESULTS_DIR, load_pairs, pair_label, zero_sum

ROOT = RESULTS_DIR / "sensitivity"


def elapsed_seconds(folder):
    # Elapsed time and done are cumulative within a domain/resume segment.
    seconds = 0.0
    previous = {}
    with (folder / "timing.csv").open() as fh:
        for pdb, count, elapsed, done in csv.reader(fh):
            segment = (pdb, int(count) - int(done))
            seconds += float(elapsed) - previous.get(segment, 0.0)
            previous[segment] = float(elapsed)
    return seconds


def scores(folder, pair, labels):
    energies = json.loads((folder / f"{pair['pdb']}.json").read_text())
    i, j = pair["pos1"], pair["pos2"]
    # Single-site energies and WT cancel under double-centering.
    raw = [-energies[f"{i}{a}_{j}{b}"] for a, b in labels]
    return zero_sum(np.array(raw).reshape(19, 19)).ravel()


def main():
    pairs = load_pairs()
    cells = np.load(RESULTS_DIR / "cells.npz")
    rows = []
    for protocol in ("local", "baseline"):
        folders = [ROOT / f"{protocol}_{seed}" for seed in (11, 29)]
        for folder in folders:
            if not (folder / "pairs.json").exists():
                raise SystemExit(f"experiment not yet available: {folder}")
            if json.loads((folder / "pairs.json").read_text()) != pairs:
                raise SystemExit(f"evaluation set changed: {folder}")
        for p in pairs:
            key = f"{p['pdb']}:{pair_label(p)}"
            truth = cells[key + ":measured"]
            a, b = [scores(f, p, cells[key + ":aa"]) for f in folders]
            rows.append([protocol, p["pdb"], pair_label(p), spearmanr(a, truth).statistic,
                         spearmanr(b, truth).statistic, spearmanr(a, b).statistic,
                         np.std(a - b) / np.sqrt(np.var(a) + np.var(b))])
        metrics = np.array([r[3:] for r in rows if r[0] == protocol])
        print(protocol, "median rho (11, 29), replicate rho, relative SD:",
              np.median(metrics, axis=0), "scoring seconds:", [elapsed_seconds(f) for f in folders])
    with (ROOT / "repacking.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["protocol", "pdb", "pair", "rho11", "rho29", "replicate_rho", "relative_sd"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
