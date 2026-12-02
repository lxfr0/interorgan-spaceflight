"""Regenerates paper/figures/suppfig_s3_factor1_mechanism.{pdf,png} (Supplementary Fig. S3).

Adds, per PI/journal statistical-reporting feedback (Nature Communications
submission requirements): individual mouse-level observations where
feasible (Panel A2), n, exact P-values, 95% confidence intervals, and
multiple-testing treatment for every panel. Panel B uses the
gene-overlap-corrected mTORC1 nested regression (Experiment 33) instead of
the original, overlap-confounded regression (Experiment 32): the original
Panel B colored the white adipose tissue bar green (p<0.05) using a
signature that shares 20 of 85 genes with the cholesterol program it was
being tested against; once those genes are removed and the analysis
repeated, no tissue reaches nominal significance (Results) -- each bar is
now labeled with its own exact P and BH q rather than color-coded, so this
is numerically explicit rather than asserted in prose.

Run directly:
    python src/figures/plot_fig3_corrected.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.effect_size import pearson_r_ci

OUT_DIR = Path("results/state_matrix")
FIG_DIR = Path("paper/figures")
WAT_TISSUE = "white adipose tissue"


def load_mtorc1_mouse_scores(tissue: str) -> pd.Series:
    df = pd.read_csv(OUT_DIR / "experiment31_pathway_proxy_scores.csv")
    df = df[(df["regulator"] == "mTORC1_signaling") & (df["tissue"] == tissue)]
    return df.set_index("mouse")["score_z"]


def load_factor_scores() -> pd.DataFrame:
    return pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)


def fmt_p(p: float) -> str:
    return "P<0.001" if p < 0.001 else f"P={p:.3f}"


def fmt_q(q: float) -> str:
    return "q<0.001" if q < 0.001 else f"q={q:.3f}"


def with_stats(a1: pd.DataFrame) -> pd.DataFrame:
    """Add exact two-sided P, 95% CI (Fisher z), and BH q (across the 6
    tissues tested) to the per-tissue mTORC1-vs-Factor1 correlations."""
    a1 = a1.copy()
    stats_rows = [pearson_r_ci(r, n) for r, n in zip(a1["r_mTORC1_vs_Factor1"], a1["n_mice"])]
    a1["p"] = [s["p"] for s in stats_rows]
    a1["ci_lo"] = [s["ci_lo"] for s in stats_rows]
    a1["ci_hi"] = [s["ci_hi"] for s in stats_rows]
    a1["q_BH_across_6_tissues"] = multipletests(a1["p"], method="fdr_bh")[1]
    return a1


def cell_pvalues(pivot_source: pd.DataFrame, value_col: str, n: int = 24) -> pd.DataFrame:
    """Exact two-sided P per (row, tissue) cell, same n=24 for every cell
    (all animals have all tissues in this discovery cohort)."""
    out = pivot_source.copy()
    out["p"] = [pearson_r_ci(r, n)["p"] if pd.notna(r) else np.nan for r in out[value_col]]
    return out


def panel_a_bars(ax, a1: pd.DataFrame) -> None:
    order = a1.sort_values("r_mTORC1_vs_Factor1")
    err_lo = order["r_mTORC1_vs_Factor1"] - order["ci_lo"]
    err_hi = order["ci_hi"] - order["r_mTORC1_vs_Factor1"]
    ax.barh(order["tissue"], order["r_mTORC1_vs_Factor1"], color="#166534",
            xerr=[err_lo, err_hi], capsize=3, ecolor="black")
    ax.axvline(0, color="black", linewidth=0.8)
    for y, (_, row) in enumerate(order.iterrows()):
        ax.text(row["ci_hi"] + 0.03, y, f"n={row['n_mice']:.0f}, {fmt_p(row['p'])}, {fmt_q(row['q_BH_across_6_tissues'])}",
                va="center", fontsize=7)
    ax.set_xlim(-1.05, 1.6)
    ax.set_xlabel("Pearson r (mTORC1 vs Factor1), 95% CI")
    ax.set_title("A. mTORC1 signaling tracks Factor1\n(uncorrected screening correlation; n=24 mice/tissue)")


def panel_a2_scatter(ax, mtorc1: pd.Series, factors: pd.DataFrame, stat_row: pd.Series) -> None:
    df = pd.concat([mtorc1.rename("mTORC1"), factors[["Factor1", "flight"]]], axis=1).dropna()
    colors = df["flight"].map({"Space Flight": "#dc2626", "Ground control": "#2563eb"})
    ax.scatter(df["mTORC1"], df["Factor1"], c=colors, s=45, edgecolor="black", linewidth=0.5, zorder=3)
    slope, intercept = np.polyfit(df["mTORC1"], df["Factor1"], 1)
    xs = np.linspace(df["mTORC1"].min(), df["mTORC1"].max(), 50)
    ax.plot(xs, slope * xs + intercept, color="black", linewidth=1, linestyle="--", zorder=2)
    ax.set_xlabel("mTORC1 signaling (z-score)")
    ax.set_ylabel("Factor1 score")
    ax.set_title(
        f"A2. {WAT_TISSUE.title()}, individual mice (n={stat_row['n_mice']:.0f})\n"
        f"r={stat_row['r_mTORC1_vs_Factor1']:.2f}, 95% CI [{stat_row['ci_lo']:.2f}, {stat_row['ci_hi']:.2f}], "
        f"{fmt_p(stat_row['p'])}, {fmt_q(stat_row['q_BH_across_6_tissues'])}"
    )
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#dc2626", markeredgecolor="black", label="Spaceflight"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#2563eb", markeredgecolor="black", label="Ground control"),
    ]
    ax.legend(handles=handles, fontsize=7, loc="best")


def panel_b_bars(ax, a2_reduced: pd.DataFrame) -> None:
    order = a2_reduced.sort_values("delta_R2_from_mTORC1_reduced")
    ax.barh(order["tissue"], order["delta_R2_from_mTORC1_reduced"], color="#9ca3af")
    ax.axvline(0, color="black", linewidth=0.8)
    for y, (_, row) in enumerate(order.iterrows()):
        ax.text(row["delta_R2_from_mTORC1_reduced"] + 0.003, y,
                f"n={row['n_mice']:.0f}, {fmt_p(row['mTORC1_reduced_p'])}, {fmt_q(row['q_BH_across_6_tissues'])}",
                va="center", fontsize=7)
    ax.set_xlim(-0.02, 0.20)
    ax.set_xlabel("$\\Delta R^2$ from adding mTORC1 (gene-overlap-corrected) to HIF1A+SREBF2 model")
    ax.set_title("B. mTORC1's unique contribution, corrected signature\nNo tissue nominally significant after BH correction (all q>0.31)")


def panel_heatmap(ax, fig, pivot_data: pd.DataFrame, pvals: pd.DataFrame, index_col: str, value_col: str, title: str):
    pivot = pivot_data.pivot_table(index=index_col, columns="tissue", values=value_col)
    ppivot = pvals.pivot_table(index=index_col, columns="tissue", values="p")
    im = ax.imshow(pivot.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pivot.columns)), pivot.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pivot.index)), pivot.index)
    for i, idx in enumerate(pivot.index):
        for j, col in enumerate(pivot.columns):
            p = ppivot.loc[idx, col] if idx in ppivot.index and col in ppivot.columns else np.nan
            if pd.notna(p) and p < 0.05:
                ax.text(j, i, "*", ha="center", va="center", color="black", fontsize=13, fontweight="bold")
    ax.set_title(title + "\n(* = uncorrected P<0.05, n=24; exact P/CI per cell in Source Data)")
    fig.colorbar(im, ax=ax, label="Pearson r", fraction=0.046)


def main():
    a1 = with_stats(pd.read_csv(OUT_DIR / "experiment32_analysis1_mtorc1_vs_factor1.csv"))
    a2_reduced = pd.read_csv(OUT_DIR / "experiment33_nested_regression_reduced.csv")
    a3 = pd.read_csv(OUT_DIR / "experiment32_analysis3_upstream_regulators.csv")
    a4 = pd.read_csv(OUT_DIR / "experiment32_analysis4_immune_connection.csv")
    a3_p = cell_pvalues(a3, "r_vs_mTORC1")
    a4_p = cell_pvalues(a4, "r_vs_mTORC1")

    factors = load_factor_scores()
    mtorc1_wat = load_mtorc1_mouse_scores(WAT_TISSUE)
    wat_row = a1[a1["tissue"] == WAT_TISSUE].iloc[0]

    fig, axes = plt.subplots(2, 3, figsize=(19, 11))

    panel_a_bars(axes[0, 0], a1)
    panel_a2_scatter(axes[0, 1], mtorc1_wat, factors, wat_row)
    panel_b_bars(axes[0, 2], a2_reduced)
    panel_heatmap(axes[1, 0], fig, a3, a3_p, "upstream_candidate", "r_vs_mTORC1",
                  "C. Upstream candidates vs. mTORC1\n(DDIT4/TSC2/RHEB/AKT pathway)")
    panel_heatmap(axes[1, 1], fig, a4, a4_p, "immune_marker", "r_vs_mTORC1",
                  "D. mTORC1 vs. immune axis\n(STAT1/NFkB/Factor2)")

    axes[1, 2].axis("off")
    axes[1, 2].text(
        0.0, 1.0,
        "All panels: Pearson correlation (two-sided), n=24 mice per tissue\n"
        "unless noted. Panel B: exact P and Benjamini-Hochberg q across the\n"
        "6 tissues tested, from the gene-overlap-corrected mTORC1 signature\n"
        "(Experiment 33). Panels C/D: uncorrected per-cell P, not adjusted\n"
        "for the 24 (C) / 30 (D) comparisons shown -- exploratory, not a\n"
        "confirmatory test; full per-cell P/CI in Source Data (Fig. 3 sheet).\n"
        "No perturbation experiment was performed; all relationships shown\n"
        "are correlational.",
        transform=axes[1, 2].transAxes, va="top", fontsize=9, family="monospace",
    )

    fig.suptitle("mTORC1: a tested candidate bridge that did not survive gene-overlap-controlled sensitivity analysis",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out_path = FIG_DIR / f"suppfig_s3_factor1_mechanism.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print("Wrote", out_path)
    plt.close(fig)

    return {"panel_a": a1, "panel_a2_wat_mouse_level": pd.concat([mtorc1_wat.rename("mTORC1"), factors["Factor1"], factors["flight"]], axis=1).dropna(),
            "panel_b": a2_reduced, "panel_c": a3_p, "panel_d": a4_p}


if __name__ == "__main__":
    main()
