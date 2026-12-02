"""Discovery Project reframing -- Phase 3: the Two-Axis Adaptation Map.
Per mouse: Factor1 (x-axis, HIF1A/hypoxia-linked flight adaptation) vs.
Factor2 (y-axis, WAT/STAT1-interferon-linked flight adaptation), colored
by flight status and shaped by genotype, to visualize common adaptation
(flight mice moving along a joint direction) vs. any genotype-dependent
divergence.

Given this project's own formal finding (no significant genotype x
flight interaction for either factor -- see the interaction-analysis
addendum), the expected honest pattern here is genotype-independent
separation by flight, NOT visibly divergent WT/KO clusters within the
flight group. The plot is built to show whatever is actually there, not
to illustrate a divergence the statistics didn't support.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT_DIR = Path("figures")
PAPER_FIG_DIR = Path("paper/figures")


def plot_two_axis_map() -> None:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    style_map = {
        ("Ground control", "Wild Type"): dict(marker="o", color="tab:blue", label="WT ground"),
        ("Ground control", "Nrf2KO"): dict(marker="s", color="tab:blue", label="Nrf2KO ground", markerfacecolor="none"),
        ("Space Flight", "Wild Type"): dict(marker="o", color="tab:red", label="WT flight"),
        ("Space Flight", "Nrf2KO"): dict(marker="s", color="tab:red", label="Nrf2KO flight", markerfacecolor="none"),
    }

    for (flight, genotype), style in style_map.items():
        sub = scores[(scores["flight"] == flight) & (scores["genotype"] == genotype)]
        ax.scatter(sub["Factor1"], sub["Factor2"], s=110, edgecolors=style["color"],
                   facecolors=style.get("markerfacecolor", style["color"]), marker=style["marker"],
                   label=style["label"], linewidths=2, alpha=0.85)

    ax.axhline(0, color="grey", linewidth=0.5, linestyle=":")
    ax.axvline(0, color="grey", linewidth=0.5, linestyle=":")
    ax.set_xlabel("Factor 1 score")
    ax.set_ylabel("Factor 2 score")
    legend = ax.legend(
        title="Group", loc="upper left", bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0, fontsize=9,
    )
    fig.tight_layout(rect=(0, 0, 0.78, 1))
    fig.canvas.draw()
    axes_box = ax.get_window_extent()
    legend_box = legend.get_window_extent()
    if legend_box.x0 <= axes_box.x1:
        raise RuntimeError("Figure 2 legend overlaps the plotting axes")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PAPER_FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "two_axis_adaptation_map.png"
    fig.savefig(out_path, dpi=150)
    print(f"Wrote {out_path}")
    for ext in ("pdf", "png"):
        paper_path = PAPER_FIG_DIR / f"fig2_two_axis_discovery.{ext}"
        fig.savefig(paper_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print(f"Wrote {paper_path}")


if __name__ == "__main__":
    plot_two_axis_map()
