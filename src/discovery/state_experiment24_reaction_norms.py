"""Nrf2 x flight interaction round -- Analysis 2: reaction-norm plots
(Ground vs Flight on x-axis, WT vs Nrf2KO as separate lines, mean +/-
SEM) for Factor1, Factor2, Factor4, Factor5.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT_DIR = Path("figures")
FACTORS = ["Factor1", "Factor2", "Factor4", "Factor5"]
FACTOR_LABELS = {
    "Factor1": "Factor1 (flight-associated,\nHIF1A/hypoxia-linked)",
    "Factor2": "Factor2 (flight-associated,\nWAT/STAT1-interferon-linked)",
    "Factor4": "Factor4 (genotype-associated,\nBAT/NF-kB-linked)",
    "Factor5": "Factor5 (genotype-associated,\nTemporal Bone/RUNX2-linked)",
}


def summarize(scores: pd.DataFrame, factor: str) -> pd.DataFrame:
    flight_order = ["Ground control", "Space Flight"]
    grouped = scores.groupby(["genotype", "flight"])[factor].agg(["mean", "sem"]).reset_index()
    grouped["flight"] = pd.Categorical(grouped["flight"], categories=flight_order, ordered=True)
    return grouped.sort_values(["genotype", "flight"])


def plot_reaction_norms() -> None:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)

    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for ax, factor in zip(axes.flat, FACTORS):
        summary = summarize(scores, factor)
        for genotype, marker, color in [("Wild Type", "o", "tab:blue"), ("Nrf2KO", "s", "tab:orange")]:
            sub = summary[summary["genotype"] == genotype]
            ax.errorbar(sub["flight"], sub["mean"], yerr=sub["sem"], marker=marker, color=color,
                        label=genotype, capsize=4, linewidth=2, markersize=8)
        ax.set_title(FACTOR_LABELS[factor], fontsize=10)
        ax.set_ylabel("Factor score")
        ax.legend(title="Genotype", fontsize=8)
        ax.axhline(0, color="grey", linewidth=0.5, linestyle=":")

    fig.suptitle("Reaction norms: MOFA+ factor scores by genotype x flight", fontsize=13)
    fig.tight_layout()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "reaction_norms_factor1_2_4_5.png"
    fig.savefig(out_path, dpi=150)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    plot_reaction_norms()
