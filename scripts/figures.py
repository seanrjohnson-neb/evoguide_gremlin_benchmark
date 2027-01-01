"""Vector figures at two-column width."""

import matplotlib.pyplot as plt
import numpy as np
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
# Areas replace the stroked radii of s=16 and s=32 at the 1.5 pt default width.
MATRIX_DOT, MEAN_DOT = 30, 51
ALIGNED_FIELDS = {
    "rms_kcal_mol": "aligned_mean_rms",
    "max_gain": "aligned_mean_max_gain",
    "severe_loss_fraction": "aligned_mean_severe_loss_fraction",
    "mean_abs_change": "aligned_mean_abs_change",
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


def select(xs, ys, flags, keep):
    return ([v for v, f in zip(xs, flags) if f == keep],
            [v for v, f in zip(ys, flags) if f == keep])


def pair_score_panel(ax, rows, grouped, key, letter, name, ylabel,
                     highlight=False, legend=False):
    """One position-pair panel, shared by Figure 1 A–D and Figure 3A."""
    x = [r["zscore"] for r in grouped]
    y = [r[ALIGNED_FIELDS[key]] for r in grouped]
    matrix_x = [r["zscore"] for r in rows]
    matrix_y = [r[key] for r in rows]
    panel_title(ax, letter, name)
    ax.set_xlabel("GREMLIN position-pair z-score")
    ax.set_ylabel(ylabel)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EAF0")
    case_matrix = [highlight and r["pdb"] == CASE_PDB for r in rows]
    marked = sum(case_matrix)
    ax.scatter(*select(matrix_x, matrix_y, case_matrix, False),
               s=MATRIX_DOT, color=PALE_BLUE, alpha=ALPHA, linewidths=0,
               label=f"Matrices ({len(rows) - marked})")
    ax.scatter(x, y, s=MEAN_DOT, color=BLUE, alpha=ALPHA, linewidths=0,
               label=f"Pair means ({len(grouped)})")
    # Last, so the highlight stays legible where a mean covers the same point.
    ax.scatter(*select(matrix_x, matrix_y, case_matrix, True),
               s=MATRIX_DOT, color=PALE_ORANGE, alpha=ALPHA, linewidths=0,
               label=f"{CASE_PDB} ({marked})")
    ax.text(.5, .99, f"{len(x)} means: ρ = {spearmanr(x, y).statistic:.3f}\n"
                     f"{len(rows)} matrices: ρ = {spearmanr(matrix_x, matrix_y).statistic:.3f}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8, linespacing=1.5)
    ax.set_xlim(-1.1, 2.8)
    ax.margins(y=.26)  # headroom for the two lines of rho
    if legend:  # the empty strip between the two left outliers and the main cloud
        ax.legend(loc="center left", bbox_to_anchor=(.08, .42), frameon=False,
                  fontsize=7, handletextpad=.3, borderpad=.1, labelspacing=.5)
    if highlight:  # xytext is in the coupling-magnitude units of this panel.
        case = next(r for r in rows if (r["pdb"], r["pair"]) == (CASE_PDB, CASE_PAIR))
        ax.annotate(f"{CASE_PDB} {CASE_PAIR.replace('-', '–')}",
                    (case["zscore"], case[key]), xytext=(-1, .492), color=ORANGE,
                    arrowprops={"arrowstyle": "-", "color": ORANGE, "shrinkB": 0})


def aggregate_figure(folder, rows, curves, grouped):
    fig, grid = plt.subplots(3, 2, figsize=(7.1, 8.9), layout="constrained")
    panels = [
        ("rms_kcal_mol", "A", "Coupling magnitude", "RMS coupling (kcal/mol)"),
        ("max_gain", "B", "Stabilization opportunity", "Best double minus WT (kcal/mol)"),
        ("severe_loss_fraction", "C", "Destabilization risk", "Fraction losing >1 kcal/mol"),
        ("mean_abs_change", "D", "Mutational sensitivity", "Mean absolute change (kcal/mol)"),
    ]
    for ax, panel in zip(grid[:2].flat, panels):
        pair_score_panel(ax, rows, grouped, *panel, highlight=ax is grid[0, 0])
    grid[1, 0].set_ylim(0, 1.27)
    grid[1, 0].set_yticks(np.linspace(0, 1, 6))
    styles = {"joint": ("Joint count", BLUE, "-"), "independent": ("Independent", TEAL, "--"),
              "signed": ("Signed z", ORANGE, "-"), "absolute": ("Absolute z", PURPLE, "-."),
              "random": ("Random", INK, ":")}
    for ax, view, letter, baseline in zip(grid[2], ("SingleSite", "Pairs"), "EF", ("single", "WT")):
        panel_title(ax, letter, view)
        for (panel, method), values in curves.items():
            if panel == view:
                label, color, style = styles[method]
                ax.plot(np.arange(1, len(values) + 1), values, style, color=color, label=label)
        ax.set_xlabel("Variants screened")
        ax.set_ylabel(f"Mean best gain vs {baseline} (kcal/mol)")
        if view == "Pairs":
            ax.set_xscale("log")
            ticks = [1, 3, 10, 30, 100, 361]
        else:
            ticks = [1, 5, 10, 15, 19]
        ax.set_xticks(ticks, labels=ticks)
        ax.legend(frameon=False, fontsize=7, loc="upper center",
                  bbox_to_anchor=(.5, -.25), ncol=3, columnspacing=1)
    save(fig, folder, "figure_1_sh3")


def case_figure(folder, reference, partners, states, expected, cycle):
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 5.1), layout="constrained")
    panels = [
        ("A", "Coevolution  /  1YP5", [r["pair"].replace("-", "–") for r in reference],
         [r["zscore"] for r in reference], "Position-pair z-score", 0),
        ("B", "SingleSite  /  S at position 52", [p for p, _ in partners],
         [s for _, s in partners], "Signed amino-acid z-score", 0),
        ("C", "Pairs  /  positions 37 and 52", ["S/T (ref.)", "W/S", "W/S expected¹"],
         [states[0]["count"], states[-1]["count"], expected], "Sequence count", 1),
        ("D", "MegaScale  /  stability", ["S/T (ref.)", "W/T", "S/S", "W/S"],
         [s["dG"] for s in states], "ΔG (kcal/mol)", 3),
    ]
    for ax, (letter, name, labels, values, xlabel, highlight) in zip(axes.flat, panels):
        panel_title(ax, letter, name)
        ax.barh(labels, values, height=.57, color=[
            ORANGE if i == highlight else BLUE for i in range(len(values))])
        ax.invert_yaxis()
        ax.set_xlabel(xlabel)
        ax.axvline(0, lw=.7, color=INK)
        width = max(values) - min(0, min(values))
        ax.set_xlim(min(0, min(values)) - (.26 * width if min(values) < 0 else 0),
                    max(values) + .29 * width)
        for i, v in enumerate(values):
            label = f"{v:,.0f}" if ax == axes[1, 0] else f"{v:.3f}"
            ax.text(v + np.sign(v) * width * .025, i, label, va="center", fontsize=8,
                    ha="left" if v >= 0 else "right")
    fig.supxlabel(f"¹ Independence of the two alignment columns.     WT-referenced interaction: {cycle:+.3f} kcal/mol.",
                  fontsize=8)
    save(fig, folder, "figure_2_1yp5")


def detail_figure(folder, rows, grouped, states, points):
    """Figure 3: the Figure 1A overview, then the 1YP5 block and matrices in detail."""
    fig = plt.figure(figsize=(7.1, 6.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, .88])
    pair_score_panel(fig.add_subplot(grid[0, 0]), rows, grouped, "rms_kcal_mol",
                     "A", "Coevolution  /  Coupling magnitude", "RMS coupling (kcal/mol)",
                     highlight=True, legend=True)

    ax = fig.add_subplot(grid[0, 1])
    x = [s["zscore"] for s in states]
    y = [s["dG"] for s in states]
    marked = {("S", "T"): (INK, "S37 / T52  (WT)", (-.5, 3.3)),
              ("W", "S"): (ORANGE, "S37W + T52S", (6.5, 4.35)),
              ("C", "C"): (TEAL, "S37C + T52C", (-10.6, 4.4))}
    panel_title(ax, "B", "SingleSite  /  1YP5 37 and 52")
    ax.set_xlabel("Signed amino-acid coupling z-score")
    ax.set_ylabel("ΔG (kcal/mol)")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EAF0")
    pick = [(s["aa37"], s["aa52"]) in marked for s in states]
    ax.scatter(*select(x, y, pick, False), s=MATRIX_DOT, color=PALE_BLUE,
               alpha=ALPHA, linewidths=0)
    ax.text(.5, .99, f"{len(states)} combinations: ρ = {spearmanr(x, y).statistic:.3f}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8)
    for key, (color, label, xytext) in marked.items():
        state = next(s for s in states if (s["aa37"], s["aa52"]) == key)
        xy = state["zscore"], state["dG"]
        ax.scatter(*xy, s=MEAN_DOT, color=color, alpha=ALPHA, linewidths=0)
        ax.annotate(label, xy, xytext=xytext, color=color, fontsize=8,
                    arrowprops={"arrowstyle": "-", "color": color, "shrinkB": 4})
    ax.margins(x=.09, y=.17)

    ax = fig.add_subplot(grid[1, :])
    panel_title(ax, "C", "Pairs  /  six 1YP5 matrices")
    ax.set_xlabel("Sequence count")
    ax.set_ylabel("ΔG (kcal/mol)")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EAF0")
    # A symlog axis keeps the combinations absent from the alignment on the plot.
    ax.set_xscale("symlog", linthresh=1, linscale=.4)
    for kind, color, size in (("double", PALE_BLUE, MATRIX_DOT),
                              ("single", PURPLE, MATRIX_DOT), ("WT", INK, MEAN_DOT)):
        chosen = [p for p in points if p["kind"] == kind]
        ax.scatter([p["count"] for p in chosen], [p["dG"] for p in chosen],
                   s=size, color=color, alpha=ALPHA, linewidths=0,
                   label=f"{kind.capitalize() if kind != 'WT' else kind} ({len(chosen):,})")
    ax.set_xticks([0, 1, 10, 100, 1000, 10000],
                  labels=["0", "1", "10", "100", "1,000", "10,000"])
    ax.margins(y=.17)
    # The three combinations labelled in B, marked again on the 37/52 matrix.
    for key, (color, label, xytext) in {
            ("S", "T"): (INK, "S37 / T52  (WT)", (.53, .045)),
            ("W", "S"): (ORANGE, "S37W + T52S", (.55, .69)),
            ("C", "C"): (TEAL, "S37C + T52C", (.17, .86))}.items():
        point = next(p for p in points
                     if p["pair"] == CASE_PAIR and (p["aa_i"], p["aa_j"]) == key)
        xy = point["count"], point["dG"]
        if point["kind"] != "WT":  # WT is already drawn in its own colour
            ax.scatter(*xy, s=MEAN_DOT, color=color, alpha=ALPHA, linewidths=0)
        ax.annotate(label, xy, xytext=xytext, textcoords="axes fraction",
                    color=color, fontsize=8,
                    arrowprops={"arrowstyle": "-", "color": color, "shrinkB": 4})
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], frameon=False, fontsize=7,
              loc="upper right", handletextpad=.3, borderpad=.1)
    save(fig, folder, "figure_3_score_vs_stability")
