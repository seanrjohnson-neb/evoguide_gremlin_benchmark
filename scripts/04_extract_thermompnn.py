#!/usr/bin/env python
"""Stage 04b: reduce ThermoMPNN's full sweeps to the benchmarked cells.

v2_ssm.py writes every double mutant within the distance cutoff -- a few
hundred thousand rows per domain per mode. This keeps only the 19x19 cells at
the benchmarked pairs and stores

    coupling(a, b) = ddG_additive(a, b) - ddG_epistatic(a, b)

which is ThermoMPNN's predicted epistasis, the quantity being compared against
the measured thermodynamic coupling.

Run inside evoguide.sif by scripts/04_thermompnn.sh.
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS_DIR, TS_ALPHABET, load_pairs, thermompnn_coupling  # noqa: E402

RAW_DIR = RESULTS_DIR / "thermompnn" / "raw"
OUT_JSON = RESULTS_DIR / "thermompnn" / "couplings.json"

# Upstream renumber_pdb() writes each half of a double mutant as
# "<wt><chain><pdb_resnum><mut>" -- e.g. "DA31A" is D31A on chain A -- and
# joins the two with ':'. The chain group is optional because upstream's
# idx_to_pdb_num has emitted a bare residue number in the past; the digits
# anchor the match either way.
MUTATION = re.compile(r"^([A-Z])([A-Z]*)(-?\d+)([A-Z])$")


def read_mode(pdb: str, mode: str, wanted_positions: set) -> dict:
    """{(pos1, mut1, pos2, mut2): ddG} for the pairs we care about.

    Keys are stored with pos1 < pos2 so that the two modes, and the measured
    matrix, can be looked up the same way regardless of the order ThermoMPNN
    happened to emit.
    """
    path = RAW_DIR / f"{pdb}_{mode}.csv"
    if not path.exists():
        raise SystemExit(f"missing {path} -- run scripts/04_thermompnn.sh")

    out = {}
    total = 0
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            total += 1
            mutation = row.get("Mutation", "")
            if ":" not in mutation:
                continue
            left, right = mutation.split(":")
            ml, mr = MUTATION.match(left), MUTATION.match(right)
            if not ml or not mr:
                continue
            p1, p2 = int(ml.group(3)), int(mr.group(3))
            if frozenset((p1, p2)) not in wanted_positions:
                continue
            if p1 <= p2:
                key = (p1, ml.group(4), p2, mr.group(4))
            else:
                key = (p2, mr.group(4), p1, ml.group(4))
            out[key] = float(row["ddG (kcal/mol)"])
    print(f"    {pdb} {mode}: {total:,} rows -> {len(out):,} at benchmarked pairs")
    return out


def main() -> int:
    domains = sys.argv[1:] or None
    pairs = load_pairs(domains)
    if not pairs:
        raise SystemExit("no pairs to extract")

    by_pdb = {}
    for p in pairs:
        by_pdb.setdefault(p["pdb"], set()).add(frozenset((p["pos1"], p["pos2"])))

    # Merge with anything an earlier partial run already produced.
    result = {}
    if OUT_JSON.exists():
        result = json.loads(OUT_JSON.read_text())

    for pdb, positions in sorted(by_pdb.items()):
        additive = read_mode(pdb, "additive", positions)
        epistatic = read_mode(pdb, "epistatic", positions)

        expected = set()
        for p in pairs:
            if p["pdb"] != pdb:
                continue
            (i, wt_i), (j, wt_j) = sorted([(p["pos1"], p["wt1"]), (p["pos2"], p["wt2"])])
            expected.update((i, a, j, b) for a in TS_ALPHABET if a != wt_i
                            for b in TS_ALPHABET if b != wt_j)
        for mode, values in (("additive", additive), ("epistatic", epistatic)):
            missing = [k for k in expected if k not in values or not math.isfinite(values[k])]
            if missing:
                raise SystemExit(f"{pdb} {mode}: missing or nonfinite {len(missing)} cells; "
                                 f"check cutoff and regenerate {RAW_DIR}/{pdb}_{mode}.csv")

        for (p1, m1, p2, m2) in sorted(expected):
            key = f"{pdb}:{p1}{m1}:{p2}{m2}"
            result[key] = {
                "additive": additive[(p1, m1, p2, m2)],
                "epistatic": epistatic[(p1, m1, p2, m2)],
            }

    if not result:
        raise SystemExit(
            "no cells matched the benchmarked pairs. The Mutation column "
            "format has probably\nchanged; look at "
            f"{RAW_DIR}/<pdb>_epistatic.csv and at MUTATION above."
        )

    # Refresh older entries too when merging a partial run.
    for entry in result.values():
        entry["coupling"] = thermompnn_coupling(entry["additive"], entry["epistatic"])
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=0, sort_keys=True) + "\n")
    print(f"  {len(result):,} cells -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
