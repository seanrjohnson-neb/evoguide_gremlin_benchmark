"""Retrospective screens restricted to the measured MegaScale SH3 grids."""

from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.special import comb
from scipy.stats import rankdata, spearmanr

from extract import fasta


DEPTH = 38864


@lru_cache(maxsize=64)
def max_weights(n):
    # Among k draws, the maximum has ascending ordinal j if the other k-1
    # draws came from the first j-1 entries. Each row sums to one.
    k = np.arange(1, n + 1)[:, None]
    return comb(np.arange(n), k - 1) / comb(n, k)


def screen(g, score, wt, start):
    """Expected outcomes at every budget, sampling without replacement within ties."""
    order = np.argsort(-score)
    values = g[order]
    edges = np.r_[0, np.flatnonzero(np.diff(score[order])) + 1, len(g)]
    best = np.maximum.accumulate(values)
    hits = np.cumsum(values > wt, dtype=float)
    optimum = g.max()
    target = start + .9 * (optimum - start)
    outcomes = np.column_stack((best, best > wt, best == optimum, best >= target,
                                best > start, best >= wt, hits))
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi - lo == 1:
            continue
        possible = np.sort(values[lo:hi])
        if lo:
            possible = np.maximum(possible, best[lo - 1])
        outcomes[lo:hi, :6] = max_weights(hi - lo) @ np.column_stack((
            possible, possible > wt, possible == optimum, possible >= target,
            possible > start, possible >= wt))
        outcomes[lo:hi, 6] = (hits[lo - 1] if lo else 0) + (
            np.arange(1, hi - lo + 1) * np.mean(values[lo:hi] > wt))
    outcomes[:, 0] -= start
    if optimum <= start:
        outcomes[:, 3] = np.nan
    outcomes[:, 6] /= np.arange(1, len(g) + 1)
    return outcomes


def frequencies(path, rows):
    pairs = sorted({(r["msa_i"], r["msa_j"]) for r in rows})
    indices = np.array(pairs) - 1
    with path.open() as fh:
        observed = np.array([np.frombuffer(seq.encode(), dtype=np.uint8)[indices]
                             for _, seq in fasta(fh)])
    if len(observed) != DEPTH:
        raise ValueError("unexpected alignment depth")
    return {pair: observed[:, p, :].astype(int) for p, pair in enumerate(pairs)}


def evaluate(rows, blocks, data, write_csv):
    observed = frequencies(data / "alignment.fasta", rows)
    with np.load(data / "gremlin_couplings.npz") as tensor:
        alphabet = str(tensor["alphabet"])
        positions = list(tensor["msa_pos"])
        scores = np.rint(tensor["scores"] * 1000) / 1000
    singles, doubles = [], []
    curves = defaultdict(list)
    for r in rows:
        cells = blocks[r["block"]]
        x, y = cells[0]["wt_i"], cells[0]["wt_j"]
        grid = {(c["aa_i"], c["aa_j"]): float(c["dG"]) for c in cells}
        wt = grid[x, y]
        keys = [(a, b) for a in alphabet if a != x for b in alphabet if b != y]
        g = np.array([grid[key] for key in keys])
        u, v = r["msa_i"], r["msa_j"]
        i, j = positions.index(u), positions.index(v)
        if i >= j or not np.isfinite(g).all():
            raise ValueError(f"invalid oriented grid: {r['block']}")
        z = scores[i, :, j, :][np.ix_([a != x for a in alphabet],
                                      [b != y for b in alphabet])].ravel()
        left, right = observed[u, v].T
        joint = np.bincount(left * 256 + right, minlength=65536)
        first, second = (np.bincount(col, minlength=256) for col in (left, right))
        counts = np.array([joint[ord(a) * 256 + ord(b)] for a, b in keys])
        product = np.array([first[ord(a)] * second[ord(b)] for a, b in keys])
        alternatives = [key for key in grid if key != (x, y)]
        highest = max(joint[ord(a) * 256 + ord(b)] for a, b in alternatives)
        default = [(a, b) for a, b in alternatives if joint[ord(a) * 256 + ord(b)] == highest]
        r.update(wt_dG=wt, max_double_dG=g.max(), max_gain=g.max() - wt,
                 severe_loss_fraction=np.mean(g - wt < -1),
                 mean_abs_change=np.mean(np.abs(g - wt)),
                 stabilizing_fraction=np.mean(g > wt),
                 max_coupling=max(float(c["thermo_dynamics"]) for c in cells
                                  if c["aa_i"] != x and c["aa_j"] != y),
                 default_pair=";".join(a + b for a, b in default),
                 default_gain=np.mean([grid[key] for key in default]) - wt)
        methods = dict(joint=counts, independent=product, signed=z, random=np.zeros(len(g)))
        ranks = {name: rankdata(-s) for name, s in methods.items() if name != "random"}
        experimental = rankdata(-g)
        for t, (a, b) in enumerate(keys):
            doubles.append(dict(block=r["block"], aa_i=a, aa_j=b, dG=g[t], gain=g[t] - wt,
                                count=counts[t], marginal_product=product[t], z=z[t],
                                experimental_rank=experimental[t],
                                **{name + "_rank": rank[t] for name, rank in ranks.items()}))
        for name, score in methods.items():
            curves["Pairs", name].append(screen(g, score, wt, wt))

        methods["absolute"] = abs(z)
        local = defaultdict(list)
        for direction, ref in enumerate((x, y)):
            for aa in alphabet.replace(ref, ""):
                idx = np.array([t for t, key in enumerate(keys) if key[direction] == aa])
                start = grid[aa, y] if direction == 0 else grid[x, aa]
                scenario = dict(block=r["block"], fixed_site="ij"[direction], fixed_aa=aa,
                                start_dG=start, best_dG=g[idx].max(),
                                visible_n=np.sum(abs(z[idx]) >= 3))
                for name, score in methods.items():
                    local[name].append(screen(g[idx], score[idx], wt, start))
                    if name in ("absolute", "signed"):
                        top = idx[score[idx] == score[idx].max()]
                        scenario[name + "_partner"] = ";".join(keys[t][1 - direction] for t in top)
                        scenario[name + "_gain"] = g[top].mean() - start
                        scenario[name + "_rank"] = rankdata(-g[idx])[np.isin(idx, top)].mean()
                singles.append(scenario)
        for name, results in local.items():
            curves["SingleSite", name].append(np.mean(results, axis=0))
    if (len(singles), len(doubles)) != (2432, 23104):
        raise ValueError("incomplete SH3 screens")
    visible = [s for s in singles if s["visible_n"]]
    print(f"Pairs default beats WT: {sum(r['default_gain'] > 0 for r in rows)}/64")
    print(f"SingleSite visible: {len(visible)}/2432; mean top gain among visible: "
          f"{np.mean([s['absolute_gain'] for s in visible]):.4f}")
    for name in ("absolute", "signed"):
        ranks = np.array([s[name + "_rank"] for s in singles])
        print(f"{name}: median top experimental rank {np.median(ranks)}, "
              f"mean percentile {(19 - ranks.mean()) / 18:.4f}")
    write_csv("table_s3_single_site.csv", singles)
    write_csv("table_s4_double_mutants.csv", doubles)
    return summarize(rows, curves)


def summarize(rows, curves):
    pdb = np.array([r["pdb"] for r in rows])
    pair = np.array([(r["msa_i"], r["msa_j"]) for r in rows])
    masks = [pdb != name for name in set(pdb)]
    masks += [np.any(pair != key, axis=1) for key in np.unique(pair, axis=0)]
    for key in ("rms_kcal_mol", "max_double_dG", "max_gain", "stabilizing_fraction", "max_coupling"):
        x, y = (np.array([r[k] for r in rows]) for k in ("zscore", key))
        def rho(m):
            return spearmanr(x[m], y[m]).statistic

        omitted = [rho(m) for m in masks]
        print(f"{key}: rho {rho(slice(None)):.4f}, without 1YP5 {rho(pdb != '1YP5'):.4f}, "
              f"omission range {min(omitted):.4f} to {max(omitted):.4f}")
    means = {}
    for (view, method), results in curves.items():
        a = np.array(results)
        mean = a.mean(axis=0)
        if view == "Pairs":
            eligible = a[np.isfinite(a[:, 0, 3]), :, 3]
            mean[:, 3] = eligible.mean(axis=0)
            print(f"{method}: mean draws to 90% of positive WT gain "
                  f"({len(eligible)} blocks): {1 + (1 - mean[:-1, 3]).sum():.2f}")
        means[view, method] = mean[:, 0]
        k = 10 if view == "Pairs" else 3
        delta = (a - curves[view, "random"])[:, k - 1, 0]
        omitted = [delta[m].mean() for m in masks]
        print(f"{view} {method}: gain advantage at {k} {delta.mean():.4f}, "
              f"without 1YP5 {delta[pdb != '1YP5'].mean():.4f}, "
              f"omission range {min(omitted):.4f} to {max(omitted):.4f}")
        print("k, mean gain, Pr(beat WT), Pr(optimum), "
              + ("Pr(90% gain), " if view == "Pairs" else "")
              + "Pr(improve start), Pr(reach WT), hit fraction")
        for budget in ([1, 5, 10, 20, 50] if view == "Pairs" else [1, 3, 5]):
            result = mean[budget - 1]
            print(budget, np.round(result if view == "Pairs" else np.delete(result, 3), 5))
    return means
