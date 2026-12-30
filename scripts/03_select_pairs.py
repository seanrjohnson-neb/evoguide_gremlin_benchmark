#!/usr/bin/env python
"""Stage 03: choose the benchmarked residue pairs and pin down their mapping.

Tsuboyama et al. measured complete 20x20 double-mutant matrices for a few
hundred residue pairs. This stage keeps the ones that

  * belong to a construct in the selected alignment,
  * are complete (all 400 cells measured), and
  * have both positions mapped to distinct alignment columns.

It writes results/pairs.json: for each surviving pair, the Tsuboyama construct
positions, the wild-type residues, the match columns, and the measured 20x20
coupling matrix.

Two checks run every time and abort on failure, because both are silent
failure modes that would produce a plausible-looking wrong answer:

  1. The amino-acid index order is read out of the site table's header rather
     than assumed, then confirmed against the measured single-mutant profiles.
  2. FAMSA constructs must match exactly; historical Pfam rows are aligned.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    FAMSA,
    PDB_TO_PFAM_ROW,
    QUICK_DOMAIN,
    RESULTS_DIR,
    TS_ALPHABET,
    ensure_dir,
    famsa_constructs,
    load_constructs,
    load_double_mutant_blocks,
    load_single_mutant_ddg,
    needleman_wunsch,
    pairs_path,
    verify_ts_alphabet,
)

def spearman(a, b) -> float:
    """Spearman's rho without a scipy dependency (no ties expected in ranks)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ra, rb = _rank(a), _rank(b)
    ra = ra - ra.mean()
    rb = rb - rb.mean()
    denom = np.sqrt((ra * ra).sum() * (rb * rb).sum())
    return float((ra * rb).sum() / denom) if denom else float("nan")


def _rank(x):
    order = np.argsort(x, kind="stable")
    ranks = np.empty(len(x), float)
    ranks[order] = np.arange(len(x), dtype=float)
    # average ties
    _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
    if counts.max() > 1:
        sums = np.zeros(len(counts))
        np.add.at(sums, inverse, ranks)
        ranks = (sums / counts)[inverse]
    return ranks


def check_alphabet_against_profiles(dg_blocks, singles) -> None:
    """Confirm the index order by correlating block marginals with singles.

    Averaging a double-mutant dG block over one axis gives, up to a constant,
    the single-mutant stability profile at the other position. If the index
    order were wrong, that correlation would collapse.
    """
    rhos = []
    for pdb, blocks in dg_blocks.items():
        for pos1, _wt1, pos2, _wt2, M in blocks:
            for pos, profile in ((pos1, np.nanmean(M, axis=1)),
                                 (pos2, np.nanmean(M, axis=0))):
                measured = singles.get((f"{pdb}.pdb", pos))
                if not measured:
                    continue
                pairs = [(profile[i], measured[aa])
                         for i, aa in enumerate(TS_ALPHABET)
                         if np.isfinite(profile[i]) and np.isfinite(measured[aa])]
                if len(pairs) < 15:
                    continue
                rhos.append(spearman([p[0] for p in pairs], [p[1] for p in pairs]))
    if not rhos:
        raise SystemExit("no profiles available to check the amino-acid order")
    median = float(np.median(rhos))
    print(f"  alphabet cross-check: {len(rhos)} profiles, median Spearman {median:+.3f}")
    if median < 0.5:
        raise SystemExit(
            f"median rho {median:+.3f} is far too low -- the amino-acid index "
            f"order {TS_ALPHABET!r} is probably wrong"
        )


def main() -> int:
    rows_json = DATA_DIR / "msa" / ("famsa_rows.json" if FAMSA else "pfam_rows.json")
    if not rows_json.exists():
        raise SystemExit(f"missing {rows_json} -- run stage 01 first")
    rows = json.loads(rows_json.read_text())

    print(f"amino-acid order from the site table header: {verify_ts_alphabet()}")

    print("loading the double-mutant table (about 270,000 rows)")
    coupling_blocks = load_double_mutant_blocks(value_column="thermo_dynamics")
    dg_blocks = load_double_mutant_blocks(value_column="dG")
    constructs = famsa_constructs() if FAMSA else load_constructs()
    row_names = {k: k for k in constructs} if FAMSA else PDB_TO_PFAM_ROW
    singles = load_single_mutant_ddg()

    # Restrict the cross-check to the domains in play; it is about this
    # benchmark's data, not about the whole Tsuboyama release.
    check_alphabet_against_profiles(
        {k: v for k, v in dg_blocks.items() if k in row_names}, singles
    )

    pairs = []
    for pdb, row_name in row_names.items():
        if pdb not in coupling_blocks:
            print(f"\n{pdb}: no complete 20x20 blocks")
            continue
        construct = constructs[pdb]
        row = rows[row_name]
        if FAMSA and construct != row["residues"]:
            raise SystemExit(f"{pdb}: mapping disagrees with the reference construct")
        alignment = (dict(enumerate(range(len(construct)))) if FAMSA
                     else needleman_wunsch(construct, row["residues"]))
        identical = sum(1 for i, j in alignment.items()
                        if construct[i] == row["residues"][j])
        print(f"\n{pdb} ({row_name}): construct {len(construct)} aa, "
              f"{identical}/{len(alignment)} identical to the alignment row")
        if identical < 0.9 * len(alignment):
            raise SystemExit(
                f"{pdb}: only {identical}/{len(alignment)} residues agree with "
                f"its Pfam row -- the mapping cannot be trusted"
            )

        for pos1, wt1, pos2, wt2, M in sorted(coupling_blocks[pdb]):
            label = f"{wt1}{pos1}-{wt2}{pos2}"
            i0, j0 = pos1 - 1, pos2 - 1
            # "X" means the site table has no row for that position, so the
            # construct sequence is unknown there and the alignment around it
            # cannot be trusted. Any other disagreement is a real error.
            if construct[i0] == "X" or construct[j0] == "X":
                print(f"   {label}: not in the single-site table, skipped")
                continue
            if construct[i0] != wt1 or construct[j0] != wt2:
                raise SystemExit(
                    f"{pdb} {label}: the double-mutant table says "
                    f"{wt1}{pos1}/{wt2}{pos2} but the construct has "
                    f"{construct[i0]}{pos1}/{construct[j0]}{pos2}"
                )
            if i0 not in alignment or j0 not in alignment:
                print(f"   {label}: outside the aligned domain")
                continue
            col1 = row["match_col"][alignment[i0]]
            col2 = row["match_col"][alignment[j0]]
            if not col1 or not col2:
                print(f"   {label}: insert state, no model column")
                continue
            if col1 == col2:
                print(f"   {label}: both positions map to column {col1}")
                continue
            measured = int(np.isfinite(M).sum())
            if measured != 400:
                print(f"   {label}: only {measured} cells measured")
                continue
            print(f"   {label}: n={measured:3d}  match columns ({col1}, {col2})  "
                  f"measured SD {np.nanstd(M):.3f} kcal/mol")
            pairs.append({
                "pdb": pdb,
                ("famsa_row" if FAMSA else "pfam_row"): row_name,
                "pos1": pos1, "wt1": wt1,
                "pos2": pos2, "wt2": wt2,
                "match_col1": col1, "match_col2": col2,
                "n_measured": measured,
                "measured_sd": float(np.nanstd(M)),
                # Row index = amino acid at pos1, column index = at pos2, both
                # in TS_ALPHABET order. null where the cell was not measured.
                "coupling": [[None if not np.isfinite(v) else float(v) for v in rowvals]
                             for rowvals in M],
            })

    expected = 52 if FAMSA else 17
    if len(pairs) != expected:
        raise SystemExit(f"expected {expected} complete matrices, found {len(pairs)}")
    if os.environ.get("SH3_SCOPE") == "quick":
        pairs = [p for p in pairs if p["pdb"] == QUICK_DOMAIN
                 and (p["pos1"], p["pos2"]) == (31, 47)]
        if len(pairs) != 1:
            raise SystemExit("expected exactly one 2M0Y D31-T47 matrix")

    ensure_dir(RESULTS_DIR)
    out = {
        "alphabet": TS_ALPHABET,
        "units": "kcal/mol",
        "value": "thermo_dynamics (measured thermodynamic coupling)",
        "source": "Tsuboyama et al. 2023, Nature 620:434, "
                  "Zenodo 10.5281/zenodo.7992926, dG_for_double_mutants_Fig4.csv",
        "pairs": pairs,
    }
    pairs_path().write_text(json.dumps(out, indent=1) + "\n")

    domains = sorted({p["pdb"] for p in pairs})
    print(f"\n{len(pairs)} complete 20x20 matrices across {len(domains)} SH3 domains")
    for pdb in domains:
        labels = [f"{p['wt1']}{p['pos1']}-{p['wt2']}{p['pos2']}"
                  for p in pairs if p["pdb"] == pdb]
        print(f"  {pdb}: {', '.join(labels)}")
    print(f"-> {pairs_path()}")
    print("\nstage 03 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
