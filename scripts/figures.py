"""Vector figures at two-column width."""

import matplotlib.pyplot as plt
import numpy as np

INK = "#162F49"
BLUE = "#25689A"
TEAL = "#007C78"
ORANGE = "#BF521D"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "pdf.fonttype": 42,
    "svg.hashsalt": "SH3", "svg.fonttype": "none",
})


def save(fig, folder, name):
    fig.savefig(folder / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(folder / f"{name}.svg", metadata={"Date": None})
    plt.close(fig)


def aggregate_figure(folder, rows, grouped, rho, grouped_rho):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.25), sharey=True, layout="constrained")
    for ax, data, key, title, stat in [
        (axes[0], rows, "rms_kcal_mol", "A   52 measured matrices", rho),
        (axes[1], grouped, "aligned_mean_rms", "B   21 aligned pairs", grouped_rho),
    ]:
        ax.set_title(title, loc="left", pad=9)
        ax.set_xlabel("GREMLIN position-pair z-score")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E4EAF0")
        ax.scatter([r["zscore"] for r in data], [r[key] for r in data], s=32,
                   color=BLUE if ax == axes[0] else TEAL, alpha=.8, edgecolor="white", lw=.5)
        ax.text(.05, .92, f"Spearman ρ = {stat:.3f}", transform=ax.transAxes)
        ax.set(xlim=(-1.1, 2.8), ylim=(.1, .62))
    axes[0].set_ylabel("RMS coupling (kcal/mol)")
    case = next(r for r in rows if r["pdb"] == "1YP5" and r["pair"] == "S37-T52")
    xy = case["zscore"], case["rms_kcal_mol"]
    axes[0].scatter(*xy, s=50, marker="D", color=ORANGE)
    axes[0].annotate("1YP5 S37–T52", xy, xytext=(-1, .482), color=ORANGE,
                     arrowprops={"arrowstyle": "-", "color": ORANGE, "shrinkB": 6})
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
