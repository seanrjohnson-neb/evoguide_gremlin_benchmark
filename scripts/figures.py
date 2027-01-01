"""Figure 3, at two-column width: EvoGuide scores against MegaScale stability."""

import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from scipy.stats import spearmanr

INK = "#162F49"
BLUE = "#25689A"
TEAL = "#007C78"
ORANGE = "#BF521D"
PURPLE = "#80549B"
PALE_BLUE = "#ADC2D3"
PALE_ORANGE = "#E9B290"
CASE_PDB = "1YP5"
CASE_PAIR = "S37-T52"
ALPHA = .75
# Unstroked, so a translucent marker stays flat instead of ringing itself.
MATRIX_DOT, MEAN_DOT = 30, 51
# The three combinations called out in both B and C: colour, label, and where
# the label sits in each panel (data coordinates in B, axes fractions in C).
MARKED = {
    ("S", "T"): (INK, "S37 / T52  (WT)", (-.5, 3.3), (.53, .045)),
    ("W", "S"): (ORANGE, "S37W + T52S", (6.5, 4.35), (.55, .69)),
    ("C", "C"): (TEAL, "S37C + T52C", (-10.6, 4.4), (.17, .86)),
}
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlecolor": "black",
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "pdf.fonttype": 42,
    "svg.hashsalt": "SH3", "svg.fonttype": "none",
})


def save(fig, folder, name):
    fig.savefig(folder / f"{name}.pdf", metadata={"CreationDate": None})
    svg = folder / f"{name}.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


def panel_title(ax, letter, name, pad=11, drop=5, shift=20):
    """The part letter out to the left, the part name centred and a little below it."""
    ax.set_title(name, loc="center")
    # Last, because set_title rebuilds the shared offset transform of all three.
    ax.set_title(letter, loc="left", pad=pad)
    offset = lambda dx, dy: ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
    ax.title.set_transform(ax.title.get_transform() + offset(0, -drop))
    ax._left_title.set_transform(ax._left_title.get_transform() + offset(-shift, 0))


def grid_panel(ax, title, xlabel):
    panel_title(ax, *title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("ΔG (kcal/mol)")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EAF0")


def select(xs, ys, flags, keep):
    return ([v for v, f in zip(xs, flags) if f == keep],
            [v for v, f in zip(ys, flags) if f == keep])


def coevolution_panel(ax, rows, grouped):
    """A: RMS thermodynamic coupling against the position-pair z-score."""
    x = [r["zscore"] for r in grouped]
    y = [r["aligned_mean_rms"] for r in grouped]
    matrix_x = [r["zscore"] for r in rows]
    matrix_y = [r["rms_kcal_mol"] for r in rows]
    panel_title(ax, "A", "Coevolution  /  Coupling magnitude")
    ax.set_xlabel("GREMLIN position-pair z-score")
    ax.set_ylabel("RMS coupling (kcal/mol)")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EAF0")
    case = [r["pdb"] == CASE_PDB for r in rows]
    marked = sum(case)
    ax.scatter(*select(matrix_x, matrix_y, case, False),
               s=MATRIX_DOT, color=PALE_BLUE, alpha=ALPHA, linewidths=0,
               label=f"Matrices ({len(rows) - marked})")
    ax.scatter(x, y, s=MEAN_DOT, color=BLUE, alpha=ALPHA, linewidths=0,
               label=f"Pair means ({len(grouped)})")
    # Last, so the highlight stays legible where a mean covers the same point.
    ax.scatter(*select(matrix_x, matrix_y, case, True),
               s=MATRIX_DOT, color=PALE_ORANGE, alpha=ALPHA, linewidths=0,
               label=f"{CASE_PDB} ({marked})")
    ax.text(.5, .99, f"{len(x)} means: ρ = {spearmanr(x, y).statistic:.3f}\n"
                     f"{len(rows)} matrices: ρ = {spearmanr(matrix_x, matrix_y).statistic:.3f}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8, linespacing=1.5)
    ax.set_xlim(-1.1, 2.8)
    ax.margins(y=.26)  # headroom for the two lines of rho
    # The empty strip between the two left outliers and the main cloud.
    ax.legend(loc="center left", bbox_to_anchor=(.08, .42), frameon=False,
              fontsize=7, handletextpad=.3, borderpad=.1, labelspacing=.5)
    hit = next(r for r in rows if (r["pdb"], r["pair"]) == (CASE_PDB, CASE_PAIR))
    ax.annotate(f"{CASE_PDB} {CASE_PAIR.replace('-', '–')}",
                (hit["zscore"], hit["rms_kcal_mol"]), xytext=(-1, .492), color=ORANGE,
                arrowprops={"arrowstyle": "-", "color": ORANGE, "shrinkB": 0})


def single_site_panel(ax, states):
    """B: the 37/52 block, signed amino-acid coupling score against stability."""
    x = [s["coupling_z"] for s in states]
    y = [s["dG"] for s in states]
    grid_panel(ax, ("B", "SingleSite  /  1YP5 37 and 52"),
               "Signed amino-acid coupling z-score")
    pick = [(s["aa_i"], s["aa_j"]) in MARKED for s in states]
    ax.scatter(*select(x, y, pick, False), s=MATRIX_DOT, color=PALE_BLUE,
               alpha=ALPHA, linewidths=0)
    ax.text(.5, .99, f"{len(states)} combinations: ρ = {spearmanr(x, y).statistic:.3f}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8)
    for key, (color, label, xytext, _) in MARKED.items():
        state = next(s for s in states if (s["aa_i"], s["aa_j"]) == key)
        xy = state["coupling_z"], state["dG"]
        ax.scatter(*xy, s=MEAN_DOT, color=color, alpha=ALPHA, linewidths=0)
        ax.annotate(label, xy, xytext=xytext, color=color, fontsize=8,
                    arrowprops={"arrowstyle": "-", "color": color, "shrinkB": 4})
    ax.margins(x=.09, y=.17)


def pairs_panel(ax, points):
    """C: all six 1YP5 matrices, alignment count against stability."""
    grid_panel(ax, ("C", "Pairs  /  six 1YP5 matrices"), "Sequence count")
    # A symlog axis keeps the combinations absent from the alignment on the plot.
    ax.set_xscale("symlog", linthresh=1, linscale=.4)
    for kind, color, size in (("double", PALE_BLUE, MATRIX_DOT),
                              ("single", PURPLE, MATRIX_DOT), ("WT", INK, MEAN_DOT)):
        chosen = [p for p in points if p["kind"] == kind]
        ax.scatter([p["msa_count"] for p in chosen], [p["dG"] for p in chosen],
                   s=size, color=color, alpha=ALPHA, linewidths=0,
                   label=f"{kind.capitalize() if kind != 'WT' else kind} ({len(chosen):,})")
    ax.set_xticks([0, 1, 10, 100, 1000, 10000],
                  labels=["0", "1", "10", "100", "1,000", "10,000"])
    ax.margins(y=.17)
    # The three combinations labelled in B, marked again on the 37/52 matrix.
    for key, (color, label, _, xytext) in MARKED.items():
        point = next(p for p in points
                     if p["pair"] == CASE_PAIR and (p["aa_i"], p["aa_j"]) == key)
        xy = point["msa_count"], point["dG"]
        if point["kind"] != "WT":  # WT is already drawn in its own colour
            ax.scatter(*xy, s=MEAN_DOT, color=color, alpha=ALPHA, linewidths=0)
        ax.annotate(label, xy, xytext=xytext, textcoords="axes fraction",
                    color=color, fontsize=8,
                    arrowprops={"arrowstyle": "-", "color": color, "shrinkB": 4})
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], frameon=False, fontsize=7,
              loc="upper right", handletextpad=.3, borderpad=.1)


def figure_3(folder, rows, grouped, states, points):
    """One dashboard per panel: Coevolution across SH3, then SingleSite and Pairs in 1YP5."""
    fig = plt.figure(figsize=(7.1, 6.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, .88])
    coevolution_panel(fig.add_subplot(grid[0, 0]), rows, grouped)
    single_site_panel(fig.add_subplot(grid[0, 1]), states)
    pairs_panel(fig.add_subplot(grid[1, :]), points)
    save(fig, folder, "figure_3_score_vs_stability")
