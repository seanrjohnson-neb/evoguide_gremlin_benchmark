"""Descriptive audit of Fig. 4 blocks. Inputs and definitions: SH3_REPRESENTATIVENESS.md."""

import csv
import hashlib
from collections import defaultdict

import numpy as np
from scipy.stats import spearmanr

from common import (DOUBLES_CSV, RAW_DIR, REFERENCE_DIR, RESULTS_DIR, TS_ALPHABET, _PAT_DMUTV5,
                    load_pairs, pair_label, verify_ts_alphabet, zero_sum)

DESIGNS = {"2A3D", "5KPH", "5UOI", "5UP5", "6MRR", "7BPM"}
METRICS = ("wt_abs", "peak", "peak_abs", "rms", "tail", "skew", "excess")
SH3 = "PF00018:SH3_1"


def block_name(p):
    return f"{p['pdb']}.pdb_dmutv5_{p['pos1']}{p['wt1']}:{p['pos2']}{p['wt2']}"


def write_table(name, rows):
    with (RESULTS_DIR / name).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_blocks(pairs):
    verify_ts_alphabet()
    with (REFERENCE_DIR / "fig4_chain_a_pfam.csv").open() as fh:
        families = {r["pdb"]: r["chain_a_pfam"] for r in csv.DictReader(fh)}
    metadata = RAW_DIR / "Double_DMS_list.csv"
    if hashlib.sha256(metadata.read_bytes()).hexdigest() != (
        "d660eb33da6b470da2c0dc8a791e48e6bed72f03cf75cd825c65e7415c34c0f8"
    ):
        raise ValueError(f"unexpected metadata version: {metadata}")
    with metadata.open() as fh:
        wt = {r["double_mut_name"]: r["wt_ep_dG"] for r in csv.DictReader(fh)}
    selected = {block_name(p): p for p in pairs}
    blocks = defaultdict(lambda: np.full((20, 20), np.nan))
    with DOUBLES_CSV.open() as fh:
        for row in csv.DictReader(fh):
            block = blocks[row["dboule_mut_name"]]
            i, j = int(row["aa1"]), int(row["aa2"])
            if np.isfinite(block[i, j]):
                raise ValueError("duplicate cell")
            block[i, j] = float(row["thermo_dynamics"])
    if set(blocks) != set(wt) or len(selected) != 17 or not selected.keys() <= blocks.keys():
        raise ValueError("check metadata and full benchmark pair set")
    for name, matrix in blocks.items():
        pdb = name.split(".pdb")[0]
        design = len(pdb) != 4 or pdb in DESIGNS
        family = "design" if design else families[pdb]
        if ";" in family:
            family = "ambiguous"
        match = _PAT_DMUTV5.fullmatch(name)
        kind = "standard" if match else "background" if "|" in name else "network"
        values = matrix[np.isfinite(matrix)]
        rms = np.sqrt(np.mean(values**2))
        normalized = (values - values.mean()) / values.std()
        wt_value = float(wt[name]) if wt[name] else np.nan
        grid_rms = np.nan
        if name in selected:
            np.testing.assert_allclose(matrix, selected[name]["coupling"])
        if match and values.size == 400:
            i, j = (TS_ALPHABET.index(match[k]) for k in (3, 5))
            np.testing.assert_allclose(matrix[i, j], wt_value)
            grid_rms = zero_sum(np.delete(np.delete(matrix, i, 0), j, 1)).std()
        yield dict(block=name, pdb=pdb, family=family, kind=kind, cells=len(values),
                   benchmark=name in selected, wt=wt_value, wt_abs=abs(wt_value),
                   peak=values.max(), peak_abs=np.abs(values).max(), rms=rms,
                   tail=np.mean(np.abs(values) > 0.5), skew=np.mean(normalized**3),
                   excess=np.mean(normalized**4)-3, grid_rms=grid_rms)


def summarize(rows):
    groups = defaultdict(list)
    for r in rows:
        if r["kind"] == "background":
            continue
        groups[r["family"]].append(r)
    summary = []
    for family, group in sorted(groups.items()):
        full = [r for r in group if r["cells"] == 400]
        summary.append(dict(family=family, domains=len({r["pdb"] for r in group}),
                            blocks=len(group), complete=len(full),
                            complete_domains=len({r["pdb"] for r in full}),
                            observed_rms=np.median([r["rms"] for r in group]),
                            **{k: np.median([r[k] for r in full]) if full else ""
                               for k in METRICS}))
    return summary


def comparisons(rows):
    groups = defaultdict(list)
    for r in rows:
        if r["kind"] == "background":
            continue
        family = r["family"]
        if family == SH3:
            groups["PF00018"].append(r)
            groups["benchmark" if r["benchmark"] else "other PF00018"].append(r)
        elif family.startswith("PF") and "SH3" not in family:
            groups["other mapped"].append(r)
        elif family == "design":
            groups["design"].append(r)
        if "SH3" in family or r["pdb"] in {"1A0N", "1V1C", "6SCW"}:
            groups["broad SH3"].append(r)
    for label, group in groups.items():
        for scheme, selected in (
            ("complete", [r for r in group if r["cells"] == 400]),
            ("90pct", [r for r in group if r["cells"] >= 360]),
            ("standard", [r for r in group if r["cells"] == 400 and r["kind"] == "standard"]),
        ):
            domains = {r["pdb"] for r in selected}
            domain_medians = [np.median([r["rms"] for r in selected if r["pdb"] == pdb])
                              for pdb in domains]
            yield dict(group=label, scheme=scheme, matrices=len(selected), domains=len(domains),
                       domain_rms=np.median(domain_medians),
                       grid_rms=np.median([r["grid_rms"] for r in selected]) if scheme == "standard" else "",
                       **{k: np.nanmedian([r[k] for r in selected]) for k in METRICS})


def influence(pairs, rows):
    with (RESULTS_DIR / "three_way_comparison.csv").open() as fh:
        data = {(r["pdb"], r["pair"]): r for r in csv.DictReader(fh)}
    groups = defaultdict(list)
    for p in pairs:
        r = data[p["pdb"], pair_label(p)]
        key = tuple(sorted((p["match_col1"], p["match_col2"])))
        groups[key].append([float(r[k]) for k in ("gremlin", "tmol", "thermompnn")])
    for key in [None, *sorted(groups)]:
        kept = [g for k, g in groups.items() if k != key]
        pooled = np.concatenate(kept)
        g, t, n = pooled.mean(0)
        equal = np.mean([np.mean(group, 0) for group in kept], 0)
        yield dict(removed="none" if key is None else "%d-%d" % key, n=len(pooled),
                   gremlin=g, tmol=t, thermompnn=n, delta_tmol=g-t, delta_neural=g-n,
                   equal_delta_tmol=equal[0]-equal[1], equal_delta_neural=equal[0]-equal[2])
    selected = [r for r in rows if r["benchmark"]]
    lookup = {r["block"]: r["grid_rms"] for r in selected}
    strength = [lookup[block_name(p)] for p in pairs]
    for arm in ("tmol", "thermompnn"):
        ordered = [data[p["pdb"], pair_label(p)] for p in pairs]
        advantage = [float(r["gremlin"])-float(r[arm]) for r in ordered]
        print(arm, "strength vs GREMLIN advantage", spearmanr(strength, advantage).statistic)


if __name__ == "__main__":
    pairs = load_pairs()
    rows = list(read_blocks(pairs))
    write_table("representativeness.csv", rows)
    write_table("family_summary.csv", summarize(rows))
    write_table("group_summary.csv", list(comparisons(rows)))
    write_table("contact_influence.csv", list(influence(pairs, rows)))
