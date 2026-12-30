"""Audit published MegaScale membership, not checkpoint-specific exposure."""

import csv
import hashlib
import io
import pickletools
import tarfile
from collections import defaultdict

from common import (RAW_DIR, RESULTS_DIR, TS_ALPHABET, famsa_constructs, load_constructs, load_pairs,
                    needleman_wunsch, pair_label)


def training_ids(blob):
    # The first entry is a flat string list. Never unpickle downloaded metadata.
    strings = []
    for op, value, _ in pickletools.genops(blob):
        if op.name == "APPENDS":
            break
        if op.name == "SHORT_BINUNICODE":
            strings.append(value)
        elif op.name not in {"PROTO", "FRAME", "EMPTY_DICT", "EMPTY_LIST", "MARK", "MEMOIZE"}:
            raise ValueError(f"unexpected training metadata: {op.name}")
    if strings[0] != "train" or len(strings) != 240:
        raise ValueError("expected the 239-construct train list")
    return {s.removesuffix(".pdb") for s in strings[1:]}


def similarity(a, b):
    mapping = needleman_wunsch(a, b)
    matches = sum(a[i] == b[j] != "X" for i, j in mapping.items())
    return matches / (len(a) + len(b) - len(mapping))


def main():
    path = RAW_DIR / "Megascale.tar.gz"
    if hashlib.md5(path.read_bytes()).hexdigest() != "935d9c165f80431d3f5fdacbe01b95da":
        raise SystemExit(f"unexpected Zenodo 13345274 archive: {path}")
    pairs = load_pairs()
    domains = {p["pdb"] for p in pairs}
    constructs = load_constructs()
    if any("famsa_row" in p for p in pairs):
        constructs.update(famsa_constructs())
    direct = defaultdict(set)
    with tarfile.open(path) as archive:
        train = training_ids(archive.extractfile("Megascale/splits.pkl").read())
        table = archive.extractfile("Megascale/csv/Megascale-D-train.csv")
        for row in csv.DictReader(io.TextIOWrapper(table)):
            name = row["WT_name"].removesuffix(".pdb")
            if name in domains:
                direct[name].add(tuple(sorted(row["mut_type"].split(":"))))

    nearest = {}
    for name in sorted(domains):
        nearest[name] = max((similarity(constructs[name], constructs[other]), other)
                            for other in train if other != name)
    with (RESULTS_DIR / "training_overlap.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["pdb", "pair", "train_list", "double_train_table",
                         "matching_cells", "nearest_other_train", "global_identity"])
        for p in pairs:
            name = p["pdb"]
            labels = pair_label(p).split("-")
            cells = {tuple(sorted((labels[0]+a, labels[1]+b)))
                     for a in TS_ALPHABET if a != p["wt1"]
                     for b in TS_ALPHABET if b != p["wt2"]}
            identity, other = nearest[name]
            writer.writerow([name, pair_label(p), name in train, bool(direct[name]),
                             len(cells & direct[name]), other, round(identity, 4)])


if __name__ == "__main__":
    main()
