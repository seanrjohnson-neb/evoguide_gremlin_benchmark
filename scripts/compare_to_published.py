#!/usr/bin/env python
"""Diff this run against the published FINDINGS section 3j numbers.

Not a test, a report. Two of the three arms should land on the published
values; the third is expected to differ and the point of printing it is to see
by how much.

  gremlin     should match to ~3 decimals. If it does not, something about the
              alignment, the column mapping or the gauge has moved -- this is
              the check that matters most, because it is the one claim the
              released EvoGuide CLI is standing in for.
  thermompnn  should match: same weights, same structures. A small difference
              is possible, since this repository runs upstream Kuhlman-Lab
              rather than the fork the published run used.
  tmol        WILL differ. The published column is tmol 0.3.0 minimizing PyMOL
              mutagenesis-wizard rotamers; this repository is tmol 1.1.0
              mutating with tmol's own packer. Different protocol, different
              number.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REFERENCE_DIR, RESULTS_DIR  # noqa: E402

PUBLISHED = REFERENCE_DIR / "expected_published.csv"
MEASURED = RESULTS_DIR / "legacy_comparison.csv"
PREDICTORS = ("gremlin", "thermompnn", "tmol")
TOLERANCE = {"gremlin": 0.005, "thermompnn": 0.02, "tmol": None}


def read(path: Path) -> dict:
    rows = {}
    with open(path) as fh:
        reader = csv.DictReader(line for line in fh if not line.startswith("#"))
        for row in reader:
            rows[(row["pdb"], row["pair"])] = {
                k: float(row[k]) for k in PREDICTORS
            }
    return rows


def main() -> int:
    if not MEASURED.exists():
        print(f"no {MEASURED} yet; run stage 06 first")
        return 0
    published, measured = read(PUBLISHED), read(MEASURED)

    shared = sorted(set(published) & set(measured))
    if not shared:
        print("no pairs in common with the published table")
        return 0
    print(f"Legacy gauge and sign: {len(shared)} of {len(published)} published pairs present")

    print(f"\n  {'predictor':<12} {'this run':>10} {'published':>10} "
          f"{'delta':>8} {'max |delta|':>12}")
    status = 0
    for name in PREDICTORS:
        mine = np.array([measured[k][name] for k in shared])
        theirs = np.array([published[k][name] for k in shared])
        delta = mine - theirs
        note = ""
        tol = TOLERANCE[name]
        if tol is None:
            note = "  (expected to differ: different protocol)"
        elif np.abs(delta).max() > tol:
            note = f"  <-- outside the {tol} tolerance"
            status = 1
        print(f"  {name:<12} {np.median(mine):+10.3f} {np.median(theirs):+10.3f} "
              f"{np.median(delta):+8.3f} {np.abs(delta).max():12.4f}{note}")

    worst = max(shared, key=lambda k: abs(measured[k]["gremlin"]
                                          - published[k]["gremlin"]))
    print(f"\n  largest GREMLIN disagreement: {worst[0]} {worst[1]}  "
          f"{measured[worst]['gremlin']:+.4f} vs {published[worst]['gremlin']:+.4f}")
    return status


if __name__ == "__main__":
    sys.exit(main())
