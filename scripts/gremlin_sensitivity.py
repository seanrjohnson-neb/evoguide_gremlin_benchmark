"""One-factor GREMLIN sensitivity checks on the completed SH3 benchmark."""

import csv
import json
import random
import subprocess

import numpy as np
from scipy.stats import spearmanr

from common import (DATA_DIR, GR_ALPHABET, RESULTS_DIR, TS_ALPHABET, ensure_dir,
                    load_pairs, pair_label, zero_sum)


def evaluate(folder, pairs, cells):
    depth = json.loads((folder / "alignment_depth.json").read_text())
    with np.load(folder / "gremlin_couplings.npz") as z:
        if str(z["alphabet"]) != GR_ALPHABET:
            raise ValueError(f"{folder}: unexpected alphabet")
        columns = list(z["msa_pos"])
        w = z["scores"].astype(float)
    accuracy, agreement = [], []
    for p in pairs:
        key = f"{p['pdb']}:{pair_label(p)}"
        i, j = (columns.index(p[k]) for k in ("match_col1", "match_col2"))
        a, b = ([GR_ALPHABET.index(x) for x in TS_ALPHABET if x != p[k]]
                for k in ("wt1", "wt2"))
        labels = [GR_ALPHABET[x] + GR_ALPHABET[y] for x in a for y in b]
        np.testing.assert_array_equal(cells[key + ":aa"], labels)
        scores = zero_sum(w[i, :, j, :][np.ix_(a, b)]).ravel()
        accuracy.append(spearmanr(scores, cells[key + ":measured"]).statistic)
        agreement.append(spearmanr(scores, cells[key + ":gremlin"]).statistic)
    return [depth[k] for k in ("n_sequences", "modeled_columns", "neff", "neff_per_l")] + [
        np.median(accuracy), np.mean(accuracy), np.median(agreement)]


def main():
    pairs = load_pairs()
    if len(pairs) != 17:
        raise SystemExit("Run the full benchmark first")
    with np.load(RESULTS_DIR / "cells.npz") as stored:
        cells = dict(stored)
    root = ensure_dir(RESULTS_DIR / "sensitivity" / "gremlin")
    msa = DATA_DIR / "msa" / "sh3_40k.fasta"
    records = msa.read_text().strip().split("\n>")
    if len(records) != 40000:
        raise SystemExit("Expected the 40k benchmark alignment")
    variants = {
        "baseline": {}, "iter50": {"opt-iter": 50}, "iter200": {"opt-iter": 200},
        "identity70": {"eff-cutoff": 0.7}, "identity90": {"eff-cutoff": 0.9},
        "lambda005": {"lam-w": 0.005}, "lambda020": {"lam-w": 0.02},
        "half11": {}, "half29": {},
    }
    with (root / "summary.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["variant", "sequences", "columns", "neff", "neff_per_reference",
                         "median_rho", "mean_rho", "median_rank_agreement"])
        frozen = root / "full.fasta"
        frozen.write_text("\n>".join(records) + "\n")
        for name, changes in variants.items():
            source = frozen
            if name.startswith("half"):
                sample = random.Random(int(name[4:])).sample(records[1:], 19999)
                source = root / f"{name}.fasta"
                source.write_text("\n>".join([records[0], *sample]) + "\n")
            folder = RESULTS_DIR / "evoguide" if name == "baseline" else root / name
            if name != "baseline":
                params = {"eff-cutoff": 0.8, "opt-iter": 100, "lam-w": 0.01, **changes}
                flags = [arg for k, v in params.items() for arg in (f"--{k}", str(v))]
                with (root / f"{name}.log").open("w") as log:
                    subprocess.run(["evoguide-coevo", str(source), "--outdir", str(folder),
                                    "--min-sep", "0", "--no-filter-on-ref", "--couplings", "none",
                                    *flags], stdout=log, stderr=subprocess.STDOUT, check=True)
            row = evaluate(folder / "data", pairs, cells)
            if name == "baseline" and not np.isclose(row[-1], 1):
                raise ValueError("Baseline rank agreement failed; check cached predictions")
            writer.writerow([name, *row])
            fh.flush()
            print(name, *row, flush=True)


if __name__ == "__main__":
    main()
