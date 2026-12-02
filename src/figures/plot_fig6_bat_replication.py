"""Regenerates paper/figures/fig5_gse295428_bat_replication.{pdf,png} (Fig. 5, BAT).

No script for this figure existed in the repository (verified by a full
src/ search) -- the PNG previously shipped in paper/figures/ had no
reproducible source. Rebuilt from the frozen replication's own output
tables: results/gse295428_replication/factor1_mouse_scores.csv (per-mouse
frozen Factor1 projection scores) and primary_exact_test.csv (the
pre-specified age-stratified exact permutation test and the descriptive
Hedges' g already computed for this comparison -- Methods).

Shows every individual mouse (all 8 BAT, all 7 usable Liver), colored by
treatment and shaped by age group, with n, the exact one- and two-sided
permutation P, and Hedges' g with its normal-approximation 95% CI
annotated per panel.

Run directly:
    python src/figures/plot_fig6_bat_replication.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA_DIR = Path("results/gse295428_replication")
FIG_DIR = Path("paper/figures")

AGE_MARKER = {3: "o", 8: "^"}
TREATMENT_COLOR = {"spaceflight": "#dc2626", "control": "#2563eb"}


def fmt_p(p: float) -> str:
    return "P<0.001" if p < 0.001 else f"P={p:.4f}"


def panel(ax, mouse_scores: pd.DataFrame, stats_row: pd.Series, tissue: str, role_label: str) -> None:
    sub = mouse_scores[mouse_scores["tissue"] == tissue]
    rng = np.random.default_rng(0)

    for treatment, color in TREATMENT_COLOR.items():
        for age, marker in AGE_MARKER.items():
            grp = sub[(sub["treatment"] == treatment) & (sub["age"] == age)]
            if grp.empty:
                continue
            x = 0 if treatment == "control" else 1
            jitter = rng.uniform(-0.08, 0.08, size=len(grp))
            ax.scatter(np.full(len(grp), x) + jitter, grp["factor1_score"], s=110, color=color,
                       marker=marker, edgecolor="black", linewidth=0.8, zorder=3)

    for x, treatment in [(0, "control"), (1, "spaceflight")]:
        vals = sub.loc[sub["treatment"] == treatment, "factor1_score"]
        ax.plot([x - 0.18, x + 0.18], [vals.mean(), vals.mean()], color="black", linewidth=2.2, zorder=4)

    ax.set_xticks([0, 1], ["Ground control", "Spaceflight"])
    ax.set_xlim(-0.5, 1.5)
    ax.axhline(0, color="grey", linewidth=0.5, linestyle=":")
    ax.set_ylabel("Frozen Factor1 projection score\n(higher = more flight-like)")

    n_sf, n_c = int(stats_row["n_spaceflight"]), int(stats_row["n_control"])
    g, g_lo, g_hi = stats_row["hedges_g_APPROXIMATE_pooled_not_stratified"], stats_row["hedges_g_ci_lo_normal_approx"], stats_row["hedges_g_ci_hi_normal_approx"]
    ax.set_title(
        f"{tissue} ({role_label}), n={n_sf + n_c} mice ({n_sf} flight, {n_c} control)\n"
        f"Age-stratified exact permutation: one-sided {fmt_p(stats_row['one_sided_p_spaceflight_gt_control'])}, "
        f"two-sided {fmt_p(stats_row['two_sided_p'])}\n"
        f"Hedges' g={g:.2f} (95% CI [{g_lo:.2f}, {g_hi:.2f}], approximate pooled, not age-stratified)",
        fontsize=10,
    )


def main():
    mouse_scores = pd.read_csv(DATA_DIR / "factor1_mouse_scores.csv")
    stats = pd.read_csv(DATA_DIR / "primary_exact_test.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12, 6.5))
    panel(axes[0], mouse_scores, stats[stats["tissue"] == "BAT"].iloc[0], "BAT", "primary, all 8 animals")
    panel(axes[1], mouse_scores, stats[stats["tissue"] == "Liver"].iloc[0], "Liver", "secondary, incomplete: 7 of 8 animals")

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#888888", markeredgecolor="black", label="3-month-old"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#888888", markeredgecolor="black", label="8-month-old"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#dc2626", markeredgecolor="black", label="Spaceflight"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#2563eb", markeredgecolor="black", label="Ground control"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9, bbox_to_anchor=(0.5, -0.02))

    fig.suptitle("Independent cross-mission concordance of the BAT component of Factor 1 (GSE295428)",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0.04, 1, 0.95])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out_path = FIG_DIR / f"fig5_gse295428_bat_replication.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print("Wrote", out_path)
    plt.close(fig)


if __name__ == "__main__":
    main()
