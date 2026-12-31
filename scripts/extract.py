"""Rebuild Supplementary Table S2 from Tsuboyama et al., Zenodo 7992926."""

import argparse
import csv
import hashlib
import io
import re
import math
import zipfile
from collections import defaultdict
from pathlib import Path

ALPHABET = "QENHDRKTSAGMCLVIWYFP"
S2 = Path("paper/table_s2_measurements.csv")


def fasta(lines):
    name = None
    parts = []
    for line in lines:
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name = line[1:].split()[0]
            parts = []
        else:
            parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def constructs():
    with Path("reference/sh3_constructs_28.fasta").open() as fh:
        return {pdb: seq for pdb, seq in fasta(fh) if pdb not in {"1TUC", "1TUD"}}


def network_cells(processed, wanted):
    digest = hashlib.sha256()
    with processed.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != "e1c52e14d27b18b846cd87c719eb3f3adae6f736e700962bb7da82fd031488e9":
        raise ValueError(f"{processed}: unexpected processed archive checksum")

    cells = defaultdict(dict)
    sites = {}
    member = "Processed_K50_dG_datasets/Tsuboyama2023_Dataset1_20230416.csv"
    pattern = re.compile(r"((\w+)\.pdb_hnet\d+)_2x_([A-Z])(\d+)([A-Z])\|([A-Z])(\d+)([A-Z])")
    with zipfile.ZipFile(processed) as archive, archive.open(member) as fh:
        for row in csv.DictReader(io.TextIOWrapper(fh)):
            match = pattern.fullmatch(row["name"])
            if not match or match[1] not in wanted:
                continue
            name, pdb, x, i, a, y, j, b = match.groups()
            site = (pdb, int(i), x, int(j), y)
            if sites.setdefault(name, site) != site or (a, b) in cells[name]:
                raise ValueError(f"{name}: inconsistent positions or duplicate cell")
            dg = float(row["deltaG"])
            if not math.isfinite(dg):
                raise ValueError(f"{name}: nonfinite deltaG")
            cells[name][a, b] = max(-1, min(5, dg))
    return sites, cells


def extract(path, processed):
    if hashlib.sha256(path.read_bytes()).hexdigest() != (
        "69f6d5a68ba961759879ab60b3f168b8fad1bce0b0b810ac490fe85001515890"
    ):
        raise ValueError(f"{path}: unexpected Zenodo archive checksum")
    refs = constructs()
    blocks = defaultdict(list)
    with zipfile.ZipFile(path) as archive:
        prefix = "Data_tables_for_figs/"
        with archive.open(prefix + "dG_site_feature_Fig3.csv") as fh:
            header = next(csv.reader(io.TextIOWrapper(fh)))
            if "".join(c[4:] for c in header if c.startswith("ddg_")) != ALPHABET:
                raise ValueError("unexpected amino acid index order")
        with archive.open(prefix + "dG_for_double_mutants_Fig4.csv") as fh:
            for row in csv.DictReader(io.TextIOWrapper(fh)):
                name = row["dboule_mut_name"]
                if name.split(".pdb_")[0] not in refs:
                    continue
                blocks[name].append((ALPHABET[int(row["aa1"])], ALPHABET[int(row["aa2"])],
                                     row["dG"], row["thermo_dynamics"]))

    complete = {name: sorted(rows) for name, rows in sorted(blocks.items()) if len(rows) == 400}
    wanted = {name for name in complete if re.fullmatch(r"\w+\.pdb_hnet\d+", name)}
    sites, network = network_cells(processed, wanted)
    if len(complete) != 64 or len(wanted) != 12 or sites.keys() != wanted:
        raise ValueError("expected 52 dmutv5 and 12 hnet blocks")
    for name, rows in complete.items():
        if name not in sites:
            match = re.fullmatch(r"(\w+)\.pdb_dmutv5_(\d+)([A-Z]):(\d+)([A-Z])", name)
            if not match:
                raise ValueError(f"{name}: unknown block type")
            pdb, i, x, j, y = match.groups()
            sites[name] = (pdb, int(i), x, int(j), y)
        pdb, i, x, j, y = sites[name]
        if not 1 <= i < j <= len(refs[pdb]) or (refs[pdb][i - 1], refs[pdb][j - 1]) != (x, y):
            raise ValueError(f"{name}: reference mismatch")
        if len({r[:2] for r in rows}) != 400:
            raise ValueError(f"duplicate cells in {name}")
        if name in network:
            for a, b, dg, _ in rows:
                if not math.isclose(float(dg), network[name][a, b], rel_tol=0, abs_tol=1e-7):
                    raise ValueError(f"{name}: Dataset 1 disagrees with Fig. 4 at {a}/{b}")
    S2.parent.mkdir(exist_ok=True)
    with S2.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["block", "pdb", "pos_i", "wt_i", "pos_j", "wt_j",
                         "aa_i", "aa_j", "dG", "thermo_dynamics"])
        for name, rows in complete.items():
            writer.writerows((name, *sites[name], *row) for row in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures_zip", type=Path)
    parser.add_argument("processed_zip", type=Path)
    args = parser.parse_args()
    extract(args.figures_zip, args.processed_zip)
