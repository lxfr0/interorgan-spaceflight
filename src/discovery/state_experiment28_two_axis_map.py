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
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT_DIR = Path("figures")
PAPER_FIG_DIR = Path("paper/figures")


def plot_two_axis_map() -> None:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    n = len(scores)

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
    ax.set_xlabel("Factor1 (flight-associated, HIF1A/hypoxia-linked)")
    ax.set_ylabel("Factor2 (flight-associated, WAT/STAT1-interferon-linked)")
    ax.set_title("Two-Axis Adaptation Map: Factor1 x Factor2 per mouse")
    ax.legend(title="Group", loc="best", fontsize=9)
    ax.text(
        0.02, 0.02,
        f"n={n} mice. Two-sided exact-Monte-Carlo permutation test per factor\n"
        "(2,000 permutations, P=(b+1)/(B+1) estimator), stratified by genotype\n"
        "(WT/Nrf2-KO shown separately by marker shape; no significant genotype or\n"
        "genotype x flight effect on either factor): Factor1 P=0.0065, Factor2 P=0.0085,\n"
        "both q=0.0212 (BH-corrected across all 5 factors).",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5,
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="#9ca3af", alpha=0.9),
    )
    fig.tight_layout()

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
