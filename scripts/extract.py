"""Rebuild Supplementary Table S2 from Tsuboyama et al., Zenodo 7992926."""

import csv
import hashlib
import io
import re
import sys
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


def extract(path):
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
                match = re.fullmatch(r"(\w+)\.pdb_dmutv5_(\d+)([A-Z]):(\d+)([A-Z])", name)
                if not match or match[1] not in refs:
                    continue
                pdb, i, x, j, y = match.groups()
                blocks[name].append((name, pdb, int(i), x, int(j), y,
                                     ALPHABET[int(row["aa1"])], ALPHABET[int(row["aa2"])],
                                     row["dG"], row["thermo_dynamics"]))

    complete = [sorted(rows) for _, rows in sorted(blocks.items()) if len(rows) == 400]
    if len(complete) != 52:
        raise ValueError(f"expected 52 complete blocks, found {len(complete)}")
    for rows in complete:
        if len({r[6:8] for r in rows}) != 400:
            raise ValueError(f"duplicate cells in {rows[0][0]}")
    S2.parent.mkdir(exist_ok=True)
    with S2.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["block", "pdb", "pos_i", "wt_i", "pos_j", "wt_j",
                         "aa_i", "aa_j", "dG", "thermo_dynamics"])
        for rows in complete:
            writer.writerows(rows)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
