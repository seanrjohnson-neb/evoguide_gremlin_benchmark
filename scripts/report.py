"""Build Figure 3 and its tables: EvoGuide dashboard scores against MegaScale stability."""

import csv
import hashlib
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from extract import S2, constructs, fasta
from figures import CASE_PAIR, CASE_PDB, figure_3

DASHBOARD = Path("results/dashboard")
DATA = DASHBOARD / "data"
PAPER = S2.parent
DEPTH = 38864


def read_csv(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(name, rows):
    with (PAPER / name).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def alignment():
    """Map each construct onto the alignment EvoGuide scored."""
    path = DATA / "alignment.fasta"
    # EvoGuide rewrites wrapped FASTA records on one line.
    if hashlib.sha256(path.read_bytes()).hexdigest() != (
        "d52f48eafb921ac62fa4e15511444189ed9945ce6b9beef4ce2c7e0859184746"
    ):
        raise ValueError("dashboard alignment differs from the frozen SH3 alignment")
    refs = constructs()
    columns = {}
    with path.open() as fh:
        for n, (name, seq) in enumerate(fasta(fh)):
            if n == 0 and name != CASE_PDB:
                raise ValueError(f"expected {CASE_PDB} as the dashboard reference")
            if name in refs:
                if name in columns or seq.replace("-", "") != refs[name]:
                    raise ValueError(f"{name}: duplicate or mismatched construct")
                columns[name] = [i for i, aa in enumerate(seq, 1) if aa != "-"]
    if columns.keys() != refs.keys():
        raise ValueError(f"missing alignment rows: {refs.keys() - columns.keys()}")
    return refs, columns


def couplings():
    # The HTML packs the upper triangle in thousandths, then sorts by magnitude.
    with np.load(DATA / "gremlin_couplings.npz") as z:
        pos, msa = z["ref_pos"], list(z["msa_pos"])
        if len(pos) != 79 or (pos == 0).sum() != 24 or 1036 not in msa:
            raise ValueError("unexpected reference coverage")
        return str(z["alphabet"]), pos, msa, np.rint(z["scores"] * 1000)


def joint_counts(pairs):
    """Per column pair, how often each ordered residue combination occurs, as Pairs counts it."""
    indices = np.array(sorted(pairs)) - 1
    with (DATA / "alignment.fasta").open() as fh:
        observed = np.array([np.frombuffer(seq.encode(), dtype=np.uint8)[indices]
                             for _, seq in fasta(fh)])
    if len(observed) != DEPTH:
        raise ValueError("unexpected alignment depth")
    return {pair: np.bincount(observed[:, p, 0].astype(int) * 256
                              + observed[:, p, 1].astype(int), minlength=65536)
            for p, pair in enumerate(sorted(pairs))}


def measurements():
    if hashlib.sha256(S2.read_bytes()).hexdigest() != (
        "9ef4905f23ce9b698e423de728e684c1e96ddc1c59f6c9653450d6d278f1384b"
    ):
        raise ValueError("unexpected Table S2; regenerate with scripts/extract.py")
    blocks = defaultdict(list)
    for row in read_csv(S2):
        blocks[row["block"]].append(row)
    return blocks


def position_pairs(refs, columns, blocks):
    """Table S1 and Figure 3A: one row per measured matrix, plus its aligned-pair mean."""
    contacts = read_csv(DATA / "coevolution_contacts.csv")
    scores = {(int(r["msa_i"]), int(r["msa_j"])): (rank, float(r["zscore"]))
              for rank, r in enumerate(contacts, 1)}
    if len(scores) != 3081 or len(contacts) != len(scores):
        raise ValueError("expected all 3,081 unique position pairs")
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
                         rank=rank, zscore=score,
                         rms_kcal_mol=np.sqrt(np.mean(coupling**2))))
    rows.sort(key=lambda r: (r["rank"], r["pdb"]))
    groups = defaultdict(list)
    for r in rows:
        groups[r["msa_i"], r["msa_j"]].append(r)
    if (len(rows), len({r["pdb"] for r in rows}), len(groups)) != (64, 26, 29):
        raise ValueError("expected 64 matrices, 26 constructs and 29 aligned pairs")
    for group in groups.values():
        mean = float(np.mean([p["rms_kcal_mol"] for p in group]))
        for r in group:
            r["aligned_pair_n"] = len(group)
            r["aligned_mean_rms"] = mean
    write_csv("table_s1_position_pairs.csv", rows)
    return rows, [g[0] for g in groups.values()]


def combinations(rows, blocks):
    """Table S3 and Figure 3B/C: the two dashboard numbers for every measured combination."""
    alphabet, _, msa, scores = couplings()
    counts = joint_counts({(r["msa_i"], r["msa_j"]) for r in rows})
    table = []
    for r in rows:
        i, j = msa.index(r["msa_i"]), msa.index(r["msa_j"])
        if i >= j:
            raise ValueError(f"unoriented pair: {r['block']}")
        matrix = scores[i, :, j, :]  # exact thousandths, as the dashboard shows them
        joint = counts[r["msa_i"], r["msa_j"]]
        cells = {(c["aa_i"], c["aa_j"]): c for c in blocks[r["block"]]}
        x, y = r["pair"][0], r["pair"].split("-")[1][0]
        # Alphabetical, like Table S2, so the two tables join row for row.
        for a in sorted(alphabet):
            for b in sorted(alphabet):
                p, q = alphabet.index(a), alphabet.index(b)
                table.append(dict(
                    block=r["block"], aa_i=a, aa_j=b,
                    kind="WT" if (a, b) == (x, y) else
                         "single" if (a == x) != (b == y) else "double",
                    coupling_z=float(matrix[p, q]) / 1000,
                    msa_count=int(joint[ord(a) * 256 + ord(b)]),
                    dG=float(cells[a, b]["dG"])))
    tally = Counter(t["kind"] for t in table)
    if len(table) != 64 * 400 or tally != {"WT": 64, "single": 2432, "double": 23104}:
        raise ValueError(f"unexpected composition of the 64 blocks: {tally}")
    write_csv("table_s3_combinations.csv", table)
    return table


def figure_data(rows, table):
    """Panel B is the 37/52 block without singles; panel C is all six 1YP5 matrices."""
    pair_of = {r["block"]: r["pair"] for r in rows}
    case = {r["block"] for r in rows if r["pdb"] == CASE_PDB}
    block, = (b for b, p in pair_of.items() if p == CASE_PAIR and b in case)
    states = [t for t in table if t["block"] == block and t["kind"] != "single"]
    points = [dict(t, pair=pair_of[t["block"]]) for t in table if t["block"] in case]
    if len(states) != 362 or len(points) != 2400:
        raise ValueError("expected 362 points in B and 2,400 in C")
    if round(next(s["coupling_z"] for s in states
                  if (s["aa_i"], s["aa_j"]) == ("W", "S")), 3) != 12.92:
        raise ValueError("SingleSite scores no longer match the dashboard")
    return states, points


def reported(rows, grouped, states, points):
    """Every number the manuscript quotes, recomputed from the frozen dashboard."""
    say = lambda label, value: print(f"{label:<44} {value}")
    x = [r["zscore"] for r in rows]
    say("3A  Spearman, 64 matrices",
        f"{spearmanr(x, [r['rms_kcal_mol'] for r in rows]).statistic:.3f}")
    say("3A  Spearman, 29 aligned-pair means",
        f"{spearmanr([r['zscore'] for r in grouped], [r['aligned_mean_rms'] for r in grouped]).statistic:.3f}")
    omitted = [spearmanr(*zip(*[(r["zscore"], r["rms_kcal_mol"]) for r in rows
                                if (r["msa_i"], r["msa_j"]) != key])).statistic
               for key in {(r["msa_i"], r["msa_j"]) for r in rows}]
    say("    leave one aligned pair out", f"{min(omitted):.3f} to {max(omitted):.3f}")

    case = sorted((r for r in rows if r["pdb"] == CASE_PDB), key=lambda r: -r["zscore"])
    say(f"{CASE_PDB} matrices with MegaScale data", len(case))
    say("    highest position-pair z-score",
        f"{case[0]['pair']} at {case[0]['zscore']:.3f}")
    say("    highest RMS thermodynamic coupling",
        f"{max(case, key=lambda r: r['rms_kcal_mol'])['pair']} at "
        f"{max(r['rms_kcal_mol'] for r in case):.3f} kcal/mol")
    hit = next(r for r in case if r["pair"] == CASE_PAIR)
    _, pos, msa, _ = couplings()
    ref = {int(m): int(p) for m, p in zip(msa, pos) if p}
    within = sorted((float(c["zscore"]) for c in read_csv(DATA / "coevolution_contacts.csv")
                     if int(c["msa_i"]) in ref and int(c["msa_j"]) in ref), reverse=True)
    say(f"    {CASE_PAIR} rank among all 3,081 pairs", hit["rank"])
    say(f"    {CASE_PAIR} rank within the domain",
        f"{within.index(hit['zscore']) + 1} of {len(within)}")

    joint = joint_counts({(hit["msa_i"], hit["msa_j"])})[hit["msa_i"], hit["msa_j"]]
    square = joint.reshape(256, 256)
    for site, axis, wt in ((37, 1, "S"), (52, 0, "T")):
        col = square.sum(axis=axis)
        best = max(range(65, 91), key=lambda c: col[c])
        say(f"    MSA column at position {site}",
            f"{wt} {100 * col[ord(wt)] / DEPTH:.1f}%, "
            f"{chr(best)} {100 * col[best] / DEPTH:.1f}%  (of {DEPTH:,})")
    say("    S37W + T52S alignment count",
        f"{next(p['msa_count'] for p in states if (p['aa_i'], p['aa_j']) == ('W', 'S')):,}")

    doubles = sorted((s for s in states if s["kind"] == "double"), key=lambda s: -s["dG"])
    for label, key in (("S37W + T52S", ("W", "S")), ("S37C + T52C", ("C", "C"))):
        s = next(s for s in doubles if (s["aa_i"], s["aa_j"]) == key)
        say(f"3B  {label}",
            f"z {s['coupling_z']:+.3f}, ΔG {s['dG']:.3f}, "
            f"rank {doubles.index(s) + 1} of {len(doubles)} by ΔG")
    say("3B  Spearman over 362 combinations",
        f"{spearmanr([s['coupling_z'] for s in states], [s['dG'] for s in states]).statistic:.3f}")
    say("3C  combinations over six matrices",
        f"{len(points):,}; {sum(p['msa_count'] == 0 for p in points)} absent from the alignment")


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
    refs, columns = alignment()
    blocks = measurements()
    rows, grouped = position_pairs(refs, columns, blocks)
    table = combinations(rows, blocks)
    states, points = figure_data(rows, table)
    figure_3(PAPER, rows, grouped, states, points)
    reported(rows, grouped, states, points)
    package()
