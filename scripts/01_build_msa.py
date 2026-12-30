#!/usr/bin/env python
"""Stage 01: produce the SH3 alignment GREMLIN is fitted to, and the
construct-to-column maps the benchmark needs.

In FAMSA mode verify the frozen alignment and index construct residues
directly, retaining terminal residues and reference-gap columns.
Historical Pfam mode has two outputs under data/msa/:

  sh3_40k.fasta    40,000 PF00018 sequences on the 48 GLOBAL match columns --
                   not reference-anchored, so every member protein occupies the
                   same column set and one fit serves all seven domains.
  pfam_rows.json   for each of the seven benchmarked proteins, its Pfam row's
                   residue string and the match column (1-based, or null for an
                   insert state) each of its residues sits in. This is what lets
                   a Tsuboyama construct position be turned into a model column.

By default both are unpacked from reference/, which is the point: Pfam releases
change, and a benchmark whose MSA moves underneath it is not reproducible.
Pass --rebuild-msa to rebuild them from the Pfam full alignment instead; the
checksum of the result is then reported against the vendored one.

    python scripts/01_build_msa.py
    python scripts/01_build_msa.py --rebuild-msa
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import random
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DATA_DIR, FAMSA, PDB_TO_PFAM_ROW, RAW_DIR, REFERENCE_DIR,
                    ensure_dir, famsa_constructs, fasta_records)

MSA_DIR = DATA_DIR / "msa"
MSA_FASTA = MSA_DIR / "sh3_40k.fasta"
ROWS_JSON = MSA_DIR / "pfam_rows.json"

VENDORED_FASTA_GZ = REFERENCE_DIR / "sh3_40k.fasta.gz"
VENDORED_ROWS = REFERENCE_DIR / "sh3_pfam_rows.json"


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def open_stockholm(path: Path):
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="latin-1")
    return open(path, encoding="latin-1")


def iter_rows(path: Path):
    """Yield (name, aligned sequence) for every sequence line in a Stockholm file."""
    with open_stockholm(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("//") or not line.strip():
                continue
            name, _, seq = line.rstrip("\n").partition(" ")
            yield name, seq.strip()


def build_from_pfam(stockholm: Path, max_seqs: int, max_gap_frac: float, seed: int):
    """Port of the case study's scripts/pfam_match_cols.py."""
    wanted_rows = set(PDB_TO_PFAM_ROW.values())

    width = None
    rows_raw = {}
    for name, seq in iter_rows(stockholm):
        if width is None:
            width = len(seq)
        if name in wanted_rows:
            rows_raw[name] = seq
    missing = wanted_rows - set(rows_raw)
    if missing:
        raise SystemExit(f"Pfam rows not found in {stockholm.name}: {sorted(missing)}")

    # Match columns are the ones that are not insert states. Pfam Stockholm
    # marks inserts with '.' or a lower-case letter; match states use '-' or an
    # upper-case letter. A column is an insert if ANY row treats it as one, so
    # this is decided from a sample rather than from one sequence.
    is_insert = [False] * width
    scanned = 0
    for _, seq in iter_rows(stockholm):
        if len(seq) != width:
            continue
        for i, c in enumerate(seq):
            if c == "." or c.islower():
                is_insert[i] = True
        scanned += 1
        if scanned >= 3000:
            break
    keep = [i for i in range(width) if not is_insert[i]]
    print(f"  alignment width {width} -> {len(keep)} global match columns")

    # Per-row: residue string, and the match column each residue falls in.
    col_of_alignment_index = {c: k + 1 for k, c in enumerate(keep)}
    maps = {}
    for name, seq in rows_raw.items():
        residues, match_col = [], []
        for i, c in enumerate(seq):
            if c in ".-":
                continue
            residues.append(c.upper())
            match_col.append(col_of_alignment_index.get(i))
        maps[name] = {
            "start": int(name.split("/")[1].split("-")[0]),
            "residues": "".join(residues),
            "match_col": match_col,
        }
        in_match = sum(1 for x in match_col if x)
        print(f"    {name}: {len(residues)} residues, {in_match} in match columns")

    # The alignment itself: match columns only, gap-filtered, de-duplicated.
    records, seen = [], set()
    for name, seq in iter_rows(stockholm):
        if len(seq) != width:
            continue
        s = "".join(seq[i] for i in keep).upper().replace(".", "-")
        if s.count("-") / len(s) > max_gap_frac:
            continue
        if s in seen:
            continue
        seen.add(s)
        records.append((name, s))
    print(f"  {len(records):,} unique sequences pass the <= {max_gap_frac:.0%} gap filter")

    random.Random(seed).shuffle(records)
    return records[:max_seqs], maps


def promote_gapless_reference(records):
    """Put a sequence with no gaps first, and say so.

    EvoGuide derives residue numbering and its coupling tensor from the first
    sequence, and drops every column where that sequence has a gap. A gapless
    reference therefore keeps all modelled columns and makes --filter-on-ref a
    no-op, so the fit does not depend on which of the two it is run with.
    """
    for index, (name, seq) in enumerate(records):
        if "-" not in seq:
            if index == 0:
                print(f"  reference: {name} (already first, gapless)")
            else:
                print(f"  reference: {name} promoted from row {index + 1} (gapless)")
                records.insert(0, records.pop(index))
            return records
    raise SystemExit(
        "no gapless sequence in the alignment: EvoGuide would drop columns and "
        "the construct-to-column mapping would no longer be complete"
    )


def write_fasta(records, path: Path) -> None:
    ensure_dir(path.parent)
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def prepare_famsa():
    path = MSA_DIR / "SH3_FAMSA_alignment.fasta"
    with gzip.open(REFERENCE_DIR / (path.name + ".gz"), "rb") as src, path.open("wb") as dst:
        shutil.copyfileobj(src, dst)
    if sha256_of(path) != os.environ["FAMSA_FASTA_SHA256"]:
        raise SystemExit(f"checksum mismatch: {path}")
    constructs = famsa_constructs()
    rows = {}
    for name, seq in fasta_records(path):
        if name not in constructs:
            continue
        if name in rows or seq.replace("-", "") != constructs[name]:
            raise SystemExit(f"{name}: duplicate or mismatched FAMSA construct")
        rows[name] = {"residues": constructs[name],
                      "match_col": [i for i, aa in enumerate(seq, 1) if aa != "-"]}
    if rows.keys() != constructs.keys():
        raise SystemExit(f"missing FAMSA constructs: {constructs.keys() - rows.keys()}")
    (MSA_DIR / "famsa_rows.json").write_text(json.dumps(rows, indent=1))
    print(f"Verified {path} and mapped {len(rows)} exact construct sequences")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rebuild-msa", action="store_true",
                    help="rebuild from the Pfam full alignment instead of using "
                         "the vendored copy")
    ap.add_argument("--vendor", action="store_true",
                    help="after a rebuild, write the result back into reference/ "
                         "(used to create the vendored copy in the first place)")
    args = ap.parse_args()

    ensure_dir(MSA_DIR)
    if FAMSA:
        prepare_famsa()
        return 0
    expected_sha = os.environ.get("MSA_FASTA_SHA256")

    if args.rebuild_msa:
        accession = os.environ.get("PFAM_ACCESSION", "PF00018")
        stockholm = RAW_DIR / "pfam" / f"{accession}_full.gz"
        if not stockholm.exists():
            raise SystemExit(
                f"{stockholm} is missing. Run stage 00 with --rebuild-msa first."
            )
        print(f"rebuilding from {stockholm}")
        records, maps = build_from_pfam(
            stockholm,
            max_seqs=int(os.environ.get("MSA_MAX_SEQS", 40000)),
            max_gap_frac=float(os.environ.get("MSA_MAX_GAP_FRAC", 0.25)),
            seed=int(os.environ.get("MSA_SEED", 0)),
        )
        records = promote_gapless_reference(records)
        write_fasta(records, MSA_FASTA)
        ROWS_JSON.write_text(json.dumps(maps, indent=1, sort_keys=True) + "\n")

        if args.vendor:
            ensure_dir(REFERENCE_DIR)
            with open(MSA_FASTA, "rb") as src, gzip.open(VENDORED_FASTA_GZ, "wb", 9) as dst:
                shutil.copyfileobj(src, dst)
            shutil.copyfile(ROWS_JSON, VENDORED_ROWS)
            print(f"  vendored -> {VENDORED_FASTA_GZ} and {VENDORED_ROWS}")
    else:
        if not VENDORED_FASTA_GZ.exists() or not VENDORED_ROWS.exists():
            raise SystemExit(
                f"{VENDORED_FASTA_GZ} or {VENDORED_ROWS} is missing; "
                f"re-run with --rebuild-msa"
            )
        print(f"unpacking vendored alignment from {VENDORED_FASTA_GZ.name}")
        with gzip.open(VENDORED_FASTA_GZ, "rb") as src, open(MSA_FASTA, "wb") as dst:
            shutil.copyfileobj(src, dst)
        shutil.copyfile(VENDORED_ROWS, ROWS_JSON)

    # Report, and check.
    with open(MSA_FASTA) as fh:
        lines = fh.read().split("\n")
    headers = [x for x in lines if x.startswith(">")]
    seqs = [x for x in lines if x and not x.startswith(">")]
    width = len(seqs[0]) if seqs else 0
    print(f"  {len(headers):,} sequences x {width} columns -> {MSA_FASTA}")
    if "-" in seqs[0]:
        raise SystemExit("the first sequence has gaps; EvoGuide would drop columns")
    print(f"  reference (first sequence): {headers[0][1:]}")

    got = sha256_of(MSA_FASTA)
    if expected_sha and got != expected_sha:
        print(f"\n  WARNING: alignment sha256 is {got},\n"
              f"           env.sh expects     {expected_sha}.\n"
              f"           Results will not match the published ones exactly.",
              file=sys.stderr)
    else:
        print(f"  sha256 {got} (matches env.sh)")

    maps = json.loads(ROWS_JSON.read_text())
    for pdb, row in sorted(PDB_TO_PFAM_ROW.items()):
        if row not in maps:
            raise SystemExit(f"{ROWS_JSON} has no entry for {pdb} ({row})")
    print(f"  {len(maps)} Pfam row maps -> {ROWS_JSON}")

    print("\nstage 01 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
