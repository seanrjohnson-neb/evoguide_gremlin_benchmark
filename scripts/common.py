"""Shared definitions for the SH3 coupling benchmark.

Imported by every stage. Deliberately dependency-light -- numpy only -- so the
same module can be imported inside all three containers.
"""

from __future__ import annotations

import collections
import csv
import json
import os
import re
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Alphabets
# ---------------------------------------------------------------------------

# Tsuboyama et al.'s amino-acid index order in dG_for_double_mutants_Fig4.csv.
# This is NOT documented anywhere upstream. It was recovered by correlating the
# double-mutant matrices' marginals against the single-mutant ddG profiles in
# dG_site_feature_Fig3.csv, which identifies it uniquely (median rho = +0.88).
# scripts/03_select_pairs.py re-runs that check every time, so a wrong order
# cannot pass silently.
TS_ALPHABET = "QENHDRKTSAGMCLVIWYFP"

# GREMLIN's (and EvoGuide's) amino-acid order.
GR_ALPHABET = "ARNDCQEGHILKMFPSTWYV"

AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
AA1 = {v: k for k, v in AA3.items()}

# ---------------------------------------------------------------------------
# The seven domains
# ---------------------------------------------------------------------------

# Tsuboyama PDB id -> the PF00018 full-alignment row its construct maps on to.
PDB_TO_PFAM_ROW = {
    "1YP5": "MYO5_YEAST/1091-1139",
    "1ZLM": "OSTF1_HUMAN/18-63",
    "2BTT": "MYO3_YEAST/1126-1174",
    "2KGT": "PTK6_HUMAN/14-64",
    "2M0Y": "DOCK1_MOUSE/15-62",
    "1GL5": "TEC_MOUSE/184-230",
    "1Y0M": "PLCG1_RAT/797-843",
}

ALL_DOMAINS = list(PDB_TO_PFAM_ROW)
QUICK_DOMAIN = "2M0Y"
FAMSA = os.environ.get("SH3_ALIGNMENT", "pfam") == "famsa"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

ROOT = Path(os.environ.get("ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = Path(os.environ.get("DATA_DIR", ROOT / "data"))
RESULTS_DIR = Path(os.environ.get("RESULTS_DIR", ROOT / "results"))
RAW_DIR = DATA_DIR / "raw"
REFERENCE_DIR = Path(os.environ.get("REFERENCE_DIR", ROOT / "reference"))

TABLES_DIR = RAW_DIR / "tsuboyama_tables" / "Data_tables_for_figs"
PDB_DIR = RAW_DIR / "tsuboyama_af" / "pdbs"

DOUBLES_CSV = TABLES_DIR / "dG_for_double_mutants_Fig4.csv"
SITES_CSV = TABLES_DIR / "dG_site_feature_Fig3.csv"


def ensure_dir(p) -> Path:
    p = Path(p)
    p.mkdir(parents=True, exist_ok=True)
    return p


# ---------------------------------------------------------------------------
# Gauge
# ---------------------------------------------------------------------------


def fasta_records(path: Path):
    name = None
    parts = []
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def famsa_constructs():
    # Circular permutations cannot be mapped by a sequential alignment.
    return {k: s for k, s in fasta_records(REFERENCE_DIR / "sh3_constructs_28.fasta")
            if k not in {"1TUC", "1TUD"}}


def thermompnn_coupling(additive: float, epistatic: float) -> float:
    """Lower predicted ddG than expected is favorable."""
    return additive - epistatic


def zero_sum(M: np.ndarray) -> np.ndarray:
    """Project a matrix into the zero-sum gauge (double-centring).

    Both the measured and the predicted matrices are put through this before
    they are compared, which removes every single-site contribution by
    construction and makes the comparison a pure test of the coupling.
    """
    return M - M.mean(0, keepdims=True) - M.mean(1, keepdims=True) + M.mean()


# ---------------------------------------------------------------------------
# Needleman-Wunsch, for construct -> Pfam-row alignment
# ---------------------------------------------------------------------------


def needleman_wunsch(a: str, b: str, match=2, mismatch=-1, gap=-6) -> dict:
    """Global alignment of two sequences; returns {index in a: index in b}.

    A heavy gap penalty is deliberate: these are the same domain in two
    numbering schemes, so the alignment should be essentially gapless and any
    gap it does open is a signal worth being reluctant about.
    """
    n, m = len(a), len(b)
    S = np.zeros((n + 1, m + 1))
    P = np.zeros((n + 1, m + 1), dtype=np.int8)
    for i in range(1, n + 1):
        S[i, 0] = gap * i
        P[i, 0] = 1
    for j in range(1, m + 1):
        S[0, j] = gap * j
        P[0, j] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = S[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            u = S[i - 1, j] + gap
            left = S[i, j - 1] + gap
            best = max(d, u, left)
            S[i, j] = best
            P[i, j] = 0 if best == d else (1 if best == u else 2)
    i, j, out = n, m, {}
    while i > 0 or j > 0:
        p = P[i, j]
        if p == 0:
            out[i - 1] = j - 1
            i -= 1
            j -= 1
        elif p == 1:
            i -= 1
        else:
            j -= 1
    return out


# ---------------------------------------------------------------------------
# Tsuboyama data
# ---------------------------------------------------------------------------

_PAT_DMUTV5 = re.compile(r"^(\w+)\.pdb_dmutv5_(\d+)([A-Z]):(\d+)([A-Z])$")
_PAT_HNET = re.compile(r"^(\w+)\.pdb_hnet\d+(?:_\d+x_)?\|([A-Z])(\d+)X\|([A-Z])(\d+)Z$")


def verify_ts_alphabet(path=None) -> str:
    """Recover Tsuboyama's amino-acid index order from the site table's header.

    dG_for_double_mutants_Fig4.csv encodes amino acids as integers 0-19 and
    never says what they mean. dG_site_feature_Fig3.csv spells the same order
    out in its column names (ddg_Q, ddg_E, ddg_N, ...), so the order can be read
    off rather than guessed. Raises if it is not TS_ALPHABET.
    """
    path = Path(path or SITES_CSV)
    with open(path, newline="") as fh:
        header = next(csv.reader(fh))
    order = "".join(c[len("ddg_"):] for c in header if c.startswith("ddg_"))
    if order != TS_ALPHABET:
        raise ValueError(
            f"{path.name} gives amino-acid order {order!r}, "
            f"but this code assumes {TS_ALPHABET!r}"
        )
    return order


def load_double_mutant_blocks(path=None, value_column="thermo_dynamics") -> dict:
    """Complete 20x20 matrices from the double-mutant table, keyed by PDB id.

    Returns {pdb: [(pos1, wt1, pos2, wt2, M), ...]} with M[a, b] the value for
    amino acid TS_ALPHABET[a] at pos1 and TS_ALPHABET[b] at pos2. Only blocks
    with all 400 rows present are kept.

    value_column is "thermo_dynamics" (the measured coupling, in kcal/mol) for
    the benchmark itself, or "dG" (the double mutant's absolute stability) for
    the alphabet-order cross-check in stage 03.
    """
    path = Path(path or DOUBLES_CSV)
    by_name = collections.defaultdict(list)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            by_name[row["dboule_mut_name"]].append(row)

    out = collections.defaultdict(list)
    for name, rows in by_name.items():
        if len(rows) != 400:
            continue
        m1 = _PAT_DMUTV5.match(name)
        m2 = _PAT_HNET.match(name)
        if m1:
            pdb = m1.group(1)
            p1, wt1 = int(m1.group(2)), m1.group(3)
            p2, wt2 = int(m1.group(4)), m1.group(5)
        elif m2:
            pdb = m2.group(1)
            p1, wt1 = int(m2.group(3)), m2.group(2)
            p2, wt2 = int(m2.group(5)), m2.group(4)
        else:
            continue
        M = np.full((20, 20), np.nan)
        for row in rows:
            try:
                M[int(row["aa1"]), int(row["aa2"])] = float(row[value_column])
            except ValueError:
                pass
        out[pdb].append((p1, wt1, p2, wt2, M))
    return dict(out)


def load_constructs(path=None) -> dict:
    """{pdb: construct sequence}, indexed so that position p is sequence[p - 1].

    Not every construct in the Tsuboyama release is numbered from 1, and a few
    have gaps in their position list, so unmeasured positions are filled with
    "X". "X" is never a wild-type residue, so a caller that checks the
    wild-type it expects -- as stage 03 does for every benchmarked position --
    cannot be fooled by the padding.
    """
    path = Path(path or SITES_CSV)
    per_pdb = collections.defaultdict(dict)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            per_pdb[row["pdb_name"]][int(row["pos"])] = row["wt_aa"]
    out = {}
    for name, positions in per_pdb.items():
        hi = max(positions)
        out[name.replace(".pdb", "")] = "".join(
            positions.get(i, "X") for i in range(1, hi + 1)
        )
    return out


def load_single_mutant_ddg(path=None) -> dict:
    """{(pdb_name_with_ext, pos): {aa: measured ddG}} from the site table."""
    path = Path(path or SITES_CSV)
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                out[(row["pdb_name"], int(row["pos"]))] = {
                    aa: float(row["ddg_" + aa]) for aa in TS_ALPHABET
                }
            except ValueError:
                pass
    return out


# ---------------------------------------------------------------------------
# The benchmark pair list, as stage 03 writes it
# ---------------------------------------------------------------------------


def pairs_path() -> Path:
    return RESULTS_DIR / "pairs.json"


def load_pairs(domains=None) -> list:
    """The benchmarked pairs, optionally restricted to some domains."""
    with open(pairs_path()) as fh:
        pairs = json.load(fh)["pairs"]
    if domains is not None:
        wanted = set(domains)
        pairs = [p for p in pairs if p["pdb"] in wanted]
    return pairs


def pair_label(p) -> str:
    return f"{p['wt1']}{p['pos1']}-{p['wt2']}{p['pos2']}"
