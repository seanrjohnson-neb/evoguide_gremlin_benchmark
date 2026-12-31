"""Vector figures at two-column width."""

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

INK = "#162F49"
BLUE = "#25689A"
TEAL = "#007C78"
ORANGE = "#BF521D"
ALIGNED_FIELDS = {
    "rms_kcal_mol": "aligned_mean_rms",
    "max_gain": "aligned_mean_max_gain",
    "severe_loss_fraction": "aligned_mean_severe_loss_fraction",
    "mean_abs_change": "aligned_mean_abs_change",
}
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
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


def aggregate_figure(folder, rows, curves, grouped):
    fig, grid = plt.subplots(3, 2, figsize=(7.1, 8.9), layout="constrained")
    panels = [
        ("rms_kcal_mol", "A   Coupling magnitude", "RMS coupling (kcal/mol)"),
        ("max_gain", "B   Stabilization opportunity", "Best double minus WT (kcal/mol)"),
        ("severe_loss_fraction", "C   Destabilization risk", "Fraction losing >1 kcal/mol"),
        ("mean_abs_change", "D   Mutational sensitivity", "Mean absolute change (kcal/mol)"),
    ]
    x = [r["zscore"] for r in grouped]
    matrix_x = [r["zscore"] for r in rows]
    for ax, (key, title, ylabel) in zip(grid[:2].flat, panels):
        y = [r[ALIGNED_FIELDS[key]] for r in grouped]
        matrix_y = [r[key] for r in rows]
        stat = spearmanr(x, y).statistic
        matrix_stat = spearmanr(matrix_x, matrix_y).statistic
        ax.set_title(title, loc="left", pad=9)
        ax.set_xlabel("GREMLIN position-pair z-score")
        ax.set_ylabel(ylabel)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E4EAF0")
        ax.scatter(matrix_x, matrix_y, s=16, color="#ADC2D3")
        ax.scatter(x, y, s=32, color=BLUE, edgecolor="white", lw=.5)
        ax.text(.5, .93, f"{len(x)} means: ρ = {stat:.3f}     {len(rows)} matrices: ρ = {matrix_stat:.3f}",
                transform=ax.transAxes, ha="center", fontsize=8)
        ax.set_xlim(-1.1, 2.8)
        ax.margins(y=.17)
    grid[1, 0].set_ylim(0, 1.15)
    grid[1, 0].set_yticks(np.linspace(0, 1, 6))
    case = next(r for r in grouped if (r["msa_i"], r["msa_j"]) == (806, 1302))
    xy = case["zscore"], case["aligned_mean_rms"]
    grid[0, 0].scatter(*xy, s=50, marker="D", color=ORANGE)
    grid[0, 0].annotate("MSA 806 / 1302", xy, xytext=(-1, .482), color=ORANGE,
                       arrowprops={"arrowstyle": "-", "color": ORANGE, "shrinkB": 6})
    styles = {"joint": ("Joint count", BLUE, "-"), "independent": ("Independent", TEAL, "--"),
              "signed": ("Signed z", ORANGE, "-"), "absolute": ("Absolute z", "#80549B", "-."),
              "random": ("Random", INK, ":")}
    for ax, view, letter, baseline in zip(grid[2], ("SingleSite", "Pairs"), "EF", ("single", "WT")):
        ax.set_title(f"{letter}   {view}", loc="left")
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
        ("A   Coevolution  /  1YP5", [r["pair"].replace("-", "–") for r in reference],
         [r["zscore"] for r in reference], "Position-pair z-score", 0),
        ("B   SingleSite  /  S at position 52", [p for p, _ in partners],
         [s for _, s in partners], "Signed amino-acid z-score", 0),
        ("C   Pairs  /  positions 37 and 52", ["S/T (ref.)", "W/S", "W/S expected¹"],
         [states[0]["count"], states[-1]["count"], expected], "Sequence count", 1),
        ("D   MegaScale  /  stability", ["S/T (ref.)", "W/T", "S/S", "W/S"],
         [s["dG"] for s in states], "ΔG (kcal/mol)", 3),
    ]
    for ax, (title, labels, values, xlabel, highlight) in zip(axes.flat, panels):
        ax.set_title(title, loc="left", pad=8)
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
