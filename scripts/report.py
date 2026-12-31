"""Link the dashboard exports to the 64 measured SH3 matrices."""

import csv
import hashlib
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from extract import ALPHABET, S2, constructs, fasta
from figures import ALIGNED_FIELDS, aggregate_figure, case_figure
from screening import evaluate

DASHBOARD = Path("results/dashboard")
DATA = DASHBOARD / "data"
PAPER = S2.parent


def read_csv(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(name, rows):
    with (PAPER / name).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def alignment():
    path = DATA / "alignment.fasta"
    # EvoGuide rewrites wrapped FASTA records on one line.
    if hashlib.sha256(path.read_bytes()).hexdigest() != (
        "d52f48eafb921ac62fa4e15511444189ed9945ce6b9beef4ce2c7e0859184746"
    ):
        raise ValueError("dashboard alignment differs from the frozen SH3 alignment")
    refs = constructs()
    columns = {}
    counts = Counter()
    with path.open() as fh:
        for n, (name, seq) in enumerate(fasta(fh)):
            if n == 0 and name != "1YP5":
                raise ValueError("expected 1YP5 as the dashboard reference")
            if name in refs:
                if name in columns or seq.replace("-", "") != refs[name]:
                    raise ValueError(f"{name}: duplicate or mismatched construct")
                columns[name] = [i for i, aa in enumerate(seq, 1) if aa != "-"]
            a, b = seq[columns["1YP5"][36] - 1], seq[columns["1YP5"][51] - 1]
            if a in ALPHABET + "-" and b in ALPHABET + "-":
                counts[a, b] += 1
    if columns.keys() != refs.keys():
        raise ValueError(f"missing alignment rows: {refs.keys() - columns.keys()}")
    return refs, columns, counts


def aggregate(refs, columns):
    if hashlib.sha256(S2.read_bytes()).hexdigest() != (
        "9ef4905f23ce9b698e423de728e684c1e96ddc1c59f6c9653450d6d278f1384b"
    ):
        raise ValueError("unexpected Table S2; regenerate with scripts/extract.py")
    contacts = read_csv(DATA / "coevolution_contacts.csv")
    scores = {(int(r["msa_i"]), int(r["msa_j"])): (rank, float(r["zscore"]))
              for rank, r in enumerate(contacts, 1)}
    if len(scores) != 3081 or len(contacts) != len(scores):
        raise ValueError("expected all 3,081 unique position pairs")
    blocks = defaultdict(list)
    for row in read_csv(S2):
        blocks[row["block"]].append(row)
    rows = []
    for block, cells in blocks.items():
        p = cells[0]
        pdb = p["pdb"]
        i, j = int(p["pos_i"]), int(p["pos_j"])
        x, y = p["wt_i"], p["wt_j"]
        if (refs[pdb][i - 1], refs[pdb][j - 1]) != (x, y):
            raise ValueError(f"{block}: reference mismatch")
        grid = {(r["aa_i"], r["aa_j"]) for r in cells}
        coupling = np.array([float(r["thermo_dynamics"]) for r in cells])
        if len(cells) != 400 or len(grid) != 400 or not np.isfinite(coupling).all():
            raise ValueError(f"{block}: expected a complete, finite 20 x 20 grid")
        u, v = columns[pdb][i - 1], columns[pdb][j - 1]
        rank, score = scores[u, v]
        rows.append(dict(block=block, pdb=pdb, pair=f"{x}{i}-{y}{j}", msa_i=u, msa_j=v,
                         rank=rank, zscore=score, rms_kcal_mol=np.sqrt(np.mean(coupling**2))))
    rows.sort(key=lambda r: (r["rank"], r["pdb"]))
    groups = defaultdict(list)
    for r in rows:
        groups[r["msa_i"], r["msa_j"]].append(r)
    if (len(rows), len({r["pdb"] for r in rows}), len(groups)) != (64, 26, 29):
        raise ValueError("expected 64 matrices, 26 constructs and 29 aligned pairs")
    curves = evaluate(rows, blocks, DATA, write_csv)
    for group in groups.values():
        means = {field: np.mean([p[key] for p in group]) for key, field in ALIGNED_FIELDS.items()}
        for r in group:
            r["aligned_pair_n"] = len(group)
            r.update(means)
    grouped = [g[0] for g in groups.values()]
    rho = spearmanr([r["zscore"] for r in rows], [r["rms_kcal_mol"] for r in rows]).statistic
    grouped_rho = spearmanr([r["zscore"] for r in grouped],
                            [r["aligned_mean_rms"] for r in grouped]).statistic
    print(f"Spearman rho: 64 matrices {rho:.6f}; 29 aligned-pair means {grouped_rho:.6f}")
    omitted = []
    for key in groups:
        keep = [r for r in rows if (r["msa_i"], r["msa_j"]) != key]
        omitted.append(spearmanr([r["zscore"] for r in keep],
                                 [r["rms_kcal_mol"] for r in keep]).statistic)
    print(f"Leave one aligned pair out: {min(omitted):.3f} to {max(omitted):.3f}")
    write_csv("table_s1_pairs.csv", rows)
    aggregate_figure(PAPER, rows, curves, grouped)
    reference = [r for r in rows if r["pdb"] == "1YP5"]
    if len(reference) != 6 or reference[0]["pair"] != "S37-T52":
        raise ValueError("unexpected highest-ranked measured 1YP5 pair")
    return reference, blocks[reference[0]["block"]]


def single_site():
    # The HTML packs the upper triangle in thousandths, then sorts by magnitude.
    with np.load(DATA / "gremlin_couplings.npz") as z:
        pos = z["ref_pos"]
        alphabet = str(z["alphabet"])
        if len(pos) != 79 or (pos == 0).sum() != 24 or 1036 not in z["msa_pos"]:
            raise ValueError("unexpected reference coverage")
        i, = np.flatnonzero(pos == 52)
        scores = np.rint(z["scores"] * 1000)
        partners = []
        for j, ref in enumerate(pos):
            if not ref or i == j:
                continue
            matrix = scores[i, :, j, :] if j > i else scores[j, :, i, :].T
            for aa, score in zip(alphabet, matrix[alphabet.index("S")]):
                if abs(score) >= 3000:
                    partners.append((f"{aa}{ref}", float(score) / 1000))
    return sorted(partners, key=lambda item: -abs(item[1]))[:3]


def case_study(reference, cells, counts):
    top = reference[0]
    pairs = read_csv(DATA / "pairs_pairs_all_nonref.csv")
    pair, = [r for r in pairs if (int(r["msa_i"]), int(r["msa_j"])) ==
             (top["msa_i"], top["msa_j"])]
    partners = single_site()
    if (pair["ref_pair_aa"], pair["nonref_pair_aa"], partners[0][0]) != ("S/T", "W/S", "W37"):
        raise ValueError("case study no longer matches the dashboard")
    if counts["W", "S"] != int(pair["nonref_pair_count"]) or counts["S", "T"] != int(pair["ref_pair_count"]):
        raise ValueError("frequency matrix disagrees with Pairs")
    expected = (sum(n for (a, _), n in counts.items() if a == "W")
                * sum(n for (_, b), n in counts.items() if b == "S") / sum(counts.values()))
    print(f"W/S observed {counts['W', 'S']}, expected {expected:.2f}; SingleSite: {partners}")
    dg = {r["aa_i"] + r["aa_j"]: float(r["dG"]) for r in cells}
    states = [dict(aa37=k[0], aa52=k[1], count=counts[k[0], k[1]],
                   dG=dg[k], change_vs_wt=dg[k] - dg["ST"]) for k in ("ST", "WT", "SS", "WS")]
    cycle = dg["WS"] - dg["WT"] - dg["SS"] + dg["ST"]
    print(f"1YP5 WT-referenced interaction: {cycle:+.6f} kcal/mol")
    write_csv("table_1yp5.csv", states)
    case_figure(PAPER, reference, partners, states, expected, cycle)


def package():
    for name in ("navigation", "coevo_dashboard", "single_site_dashboard", "pairs_dashboard",
                 "network", "groupsim_builder"):
        if not (DASHBOARD / f"{name}.html").is_file():
            raise FileNotFoundError(f"missing {name}.html; run ./run.sh")
    params = json.loads((DATA / "run_parameters.json").read_text())["parameters"]
    if params["couplings"] != "full" or not params["generate_pairwise"]:
        raise ValueError("incomplete dashboard; run ./run.sh")
    with zipfile.ZipFile(PAPER / "evoguide_sh3.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(DASHBOARD.rglob("*")):
            if path.is_file():
                info = zipfile.ZipInfo(str(path.relative_to(DASHBOARD)))
                archive.writestr(info, path.read_bytes(), compress_type=zipfile.ZIP_DEFLATED)


if __name__ == "__main__":
    refs, columns, counts = alignment()
    reference, cells = aggregate(refs, columns)
    case_study(reference, cells, counts)
    package()
