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
from figures import ALIGNED_FIELDS, aggregate_figure, case_figure, detail_figure
from screening import evaluate, frequencies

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
    return rows, grouped, reference, blocks[reference[0]["block"]], blocks


def couplings():
    # The HTML packs the upper triangle in thousandths, then sorts by magnitude.
    with np.load(DATA / "gremlin_couplings.npz") as z:
        pos, msa = z["ref_pos"], list(z["msa_pos"])
        if len(pos) != 79 or (pos == 0).sum() != 24 or 1036 not in msa:
            raise ValueError("unexpected reference coverage")
        return str(z["alphabet"]), pos, msa, np.rint(z["scores"] * 1000)


def site_pair(alphabet, pos, scores, ref_i, ref_j):
    """SingleSite scores for one reference position pair, indexed [aa at i][aa at j]."""
    i, = np.flatnonzero(pos == ref_i)
    j, = np.flatnonzero(pos == ref_j)
    return (scores[i, :, j, :] if j > i else scores[j, :, i, :].T).astype(float) / 1000


def single_site():
    alphabet, pos, _, scores = couplings()
    i, = np.flatnonzero(pos == 52)
    partners = []
    for j, ref in enumerate(pos):
        if not ref or i == j:
            continue
        matrix = scores[i, :, j, :] if j > i else scores[j, :, i, :].T
        for aa, score in zip(alphabet, matrix[alphabet.index("S")]):
            if abs(score) >= 3000:
                partners.append((f"{aa}{ref}", float(score) / 1000))
    return sorted(partners, key=lambda item: -abs(item[1]))[:3]


def single_site_scores(rows):
    """Table S5: the SingleSite score for all 400 combinations of every measured block."""
    alphabet, _, msa, scores = couplings()
    table = []
    for r in rows:
        i, j = msa.index(r["msa_i"]), msa.index(r["msa_j"])
        if i >= j:
            raise ValueError(f"unoriented pair: {r['block']}")
        matrix = scores[i, :, j, :]  # exact thousandths, so the CSV matches S4 `z`
        table.extend(dict(block=r["block"], aa_i=a, aa_j=b, z=float(matrix[p, q]) / 1000)
                     for p, a in enumerate(alphabet) for q, b in enumerate(alphabet))
    doubles = {(d["block"], d["aa_i"], d["aa_j"]): float(d["z"])
               for d in read_csv(PAPER / "table_s4_double_mutants.csv")}
    if len(table) != 64 * 400 or len(doubles) != 23104:
        raise ValueError("expected 400 combinations in each of the 64 blocks")
    if any(doubles[key] != t["z"] for t in table
           if (key := (t["block"], t["aa_i"], t["aa_j"])) in doubles):
        raise ValueError("Table S5 disagrees with the 361 doubles in Table S4")
    write_csv("table_s5_single_site_scores.csv", table)


def pair_counts(rows, blocks):
    """Figure 3C: all 400 combinations of each 1YP5 pair, as the Pairs view counts them."""
    case = [r for r in rows if r["pdb"] == "1YP5"]
    observed = frequencies(DATA / "alignment.fasta", case)
    points = []
    for r in case:
        left, right = observed[r["msa_i"], r["msa_j"]].T
        joint = np.bincount(left * 256 + right, minlength=65536)
        cells = blocks[r["block"]]
        x, y = cells[0]["wt_i"], cells[0]["wt_j"]
        for c in cells:
            a, b = c["aa_i"], c["aa_j"]
            count = int(joint[ord(a) * 256 + ord(b)])
            points.append(dict(block=r["block"], pair=r["pair"], aa_i=a, aa_j=b,
                               dG=float(c["dG"]),
                               kind="WT" if (a, b) == (x, y) else
                                    "single" if (a == x) != (b == y) else "double",
                               count=count))
    tally = Counter(p["kind"] for p in points)
    if tally != {"WT": 6, "single": 228, "double": 2166}:
        raise ValueError(f"unexpected 1YP5 composition: {tally}")
    print(f"1YP5 Pairs view: {len(points)} combinations over {len(case)} matrices; "
          f"{sum(p['count'] == 0 for p in points)} absent from the alignment")
    return points


def detail(rows, grouped, cells, blocks):
    """Figure 3B: every measured 37/52 combination, SingleSite score against stability."""
    alphabet, pos, _, scores = couplings()
    matrix = site_pair(alphabet, pos, scores, 37, 52)
    if matrix.shape != (20, 20) or round(float(matrix[alphabet.index("W"),
                                                      alphabet.index("S")]), 3) != 12.92:
        raise ValueError("SingleSite scores no longer match the dashboard")
    wt_i, wt_j = cells[0]["wt_i"], cells[0]["wt_j"]
    states = [dict(aa37=c["aa_i"], aa52=c["aa_j"], dG=float(c["dG"]),
                   zscore=float(matrix[alphabet.index(c["aa_i"]), alphabet.index(c["aa_j"])]))
              for c in cells if (c["aa_i"] == wt_i) == (c["aa_j"] == wt_j)]
    if len(states) != 362 or len({(s["aa37"], s["aa52"]) for s in states}) != 362:
        raise ValueError("expected the reference and 361 doubles")
    rho = spearmanr([s["zscore"] for s in states], [s["dG"] for s in states]).statistic
    print(f"1YP5 37/52 SingleSite score vs dG: rho {rho:.6f} over the reference "
          f"and {len(states) - 1} doubles; the 38 single substitutions are left out")
    detail_figure(PAPER, rows, grouped, states, pair_counts(rows, blocks))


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
    rows, grouped, reference, cells, blocks = aggregate(refs, columns)
    case_study(reference, cells, counts)
    single_site_scores(rows)
    detail(rows, grouped, cells, blocks)
    package()
