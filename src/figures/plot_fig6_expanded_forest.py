"""Regenerates paper/figures/fig6_expanded_tissue_forest.png -- the main-text
forest/dot panel showing the frozen Factor 1 projection's effect size
(Hedges' g, normal-approximation 95% CI) across every tissue tested in the
GSE295428 replication: BAT (primary, positive), Liver (secondary/incomplete,
null), and all 11 expanded-tissue analogues (9 complete, BH-corrected as one
family per amendment 4; 2 secondary/incomplete -- one metadata-incomplete
from the outset (myeloid cerebellum), one found QC-incomplete only while
building pseudobulk (skeletal stem cells, amendment 5) -- reported but
excluded from BH correction).

Shows every tested tissue, not only BAT, so the positive BAT result cannot
be read as selectively reported after a prospectively specified expanded
search that came back null everywhere else.

Run directly: python src/figures/plot_fig6_expanded_forest.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS_DIR = Path("results/gse295428_replication")
FIG_DIR = Path("paper/figures")

COMPLETE_SIG_COLOR = "#b3382c"     # BAT: complete family, q<0.05
COMPLETE_NS_COLOR = "#6b7280"      # complete family, not significant after BH
INCOMPLETE_COLOR = "#9ca3af"       # secondary/incomplete, open marker

DISPLAY_NAME = {
    "BAT": "BAT", "Liver": "Liver",
    "Myeloid_Forebrain": "Myeloid forebrain", "Myeloid_Hippocampus": "Myeloid hippocampus",
    "Non-myeloid_Forebrain": "Non-myeloid forebrain", "Non-myeloid_Hippocampus": "Non-myeloid hippocampus",
    "Non-myeloid_Cerebellum": "Non-myeloid cerebellum", "Myeloid_Cerebellum": "Myeloid cerebellum",
    "GAT": "Gonadal adipose (GAT)", "MAT": "Mesenteric adipose (MAT)", "SCAT": "Subcutaneous adipose (SCAT)",
    "Bone": "Bone", "Skeletal_Stem_Cells": "Skeletal stem cells",
    "Cerebrum": "cerebrum", "white_adipose_tissue": "white adipose tissue", "Temporal_Bone": "temporal bone",
}


def display(name: str) -> str:
    return DISPLAY_NAME.get(name, name.replace("_", " "))


def fmt_p(p) -> str:
    if pd.isna(p):
        return "P=NA"
    return "P<0.001" if p < 0.001 else f"P={p:.4f}"


def main():
    primary = pd.read_csv(RESULTS_DIR / "primary_exact_test.csv")
    expanded = pd.read_csv(RESULTS_DIR / "expanded_tissue_projection_results.csv")
    factor1_expanded = expanded[expanded["factor"] == "Factor1"].copy()

    rows = []
    for _, r in primary.iterrows():
        rows.append({
            "label": r["tissue"], "osd457_source": r["tissue"], "g": r["hedges_g_APPROXIMATE_pooled_not_stratified"],
            "ci_lo": r["hedges_g_ci_lo_normal_approx"], "ci_hi": r["hedges_g_ci_hi_normal_approx"],
            "role": "BAT_PRIMARY" if r["role"] == "PRIMARY" else "LIVER_SECONDARY_INCOMPLETE",
            "n": r["n_animals"], "one_sided_p": r["one_sided_p_spaceflight_gt_control"],
            "two_sided_p": r["two_sided_p"], "q_bh": np.nan,
        })

    for _, r in factor1_expanded.iterrows():
        rows.append({
            "label": r["gse295428_analogue_tissue"], "osd457_source": r["osd457_source_tissue"],
            "g": r["hedges_g_APPROXIMATE_pooled_not_stratified"],
            "ci_lo": r["hedges_g_ci_lo_normal_approx"], "ci_hi": r["hedges_g_ci_hi_normal_approx"],
            "q_bh": r["q_bh_complete_family"],
            "role": "EXPANDED_" + r["tissue_analysis_role"].upper(),
            "n": r["n_animals"], "one_sided_p": r["one_sided_p"], "two_sided_p": r["two_sided_p"],
        })

    df = pd.DataFrame(rows)
    # Order: BAT first, Liver second, then complete-family expanded tissues sorted by g descending, then incomplete ones.
    order_key = {"BAT_PRIMARY": 0, "LIVER_SECONDARY_INCOMPLETE": 1, "EXPANDED_COMPLETE_FAMILY": 2, "EXPANDED_SECONDARY_INCOMPLETE": 3}
    df["order_key"] = df["role"].map(order_key)
    df = df.sort_values(["order_key", "g"], ascending=[True, False]).reset_index(drop=True)
    df["y"] = np.arange(len(df))[::-1]

    fig, ax = plt.subplots(figsize=(9, 7.8))
    for _, r in df.iterrows():
        if r["role"] == "BAT_PRIMARY":
            color, marker, fill = COMPLETE_SIG_COLOR, "o", True
        elif r["role"] == "LIVER_SECONDARY_INCOMPLETE":
            color, marker, fill = INCOMPLETE_COLOR, "s", False
        elif r["role"] == "EXPANDED_COMPLETE_FAMILY":
            sig = pd.notna(r["q_bh"]) and r["q_bh"] < 0.05
            color, marker, fill = (COMPLETE_SIG_COLOR if sig else COMPLETE_NS_COLOR), "o", sig
        else:
            color, marker, fill = INCOMPLETE_COLOR, "D", False

        ax.plot([r["ci_lo"], r["ci_hi"]], [r["y"], r["y"]], color=color, linewidth=1.4, zorder=2)
        ax.scatter([r["g"]], [r["y"]], s=70, marker=marker, facecolor=color if fill else "white",
                   edgecolor=color, linewidth=1.6, zorder=3)

    ax.axvline(0, color="#111827", linewidth=0.8, linestyle="-", zorder=1)
    ax.set_yticks(df["y"])
    labels = [display(r["label"]) + (f"  ({display(r['osd457_source'])})" if r["label"] != r["osd457_source"] else "")
              + f"  n={r['n']:.0f}"
              for _, r in df.iterrows()]
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel("Hedges' g (spaceflight vs. control), approximate normal-approx. 95% CI", fontsize=9.5)
    ax.set_title("Frozen Factor 1 projection: BAT, liver, and 11 expanded-tissue\nanalogues (GSE295428)",
                  fontsize=11, fontweight="bold")

    for _, r in df.iterrows():
        q_text = f", q={r['q_bh']:.3f}" if pd.notna(r["q_bh"]) else ""
        ax.text(7.4, r["y"], f"1-sided {fmt_p(r['one_sided_p'])}{q_text}", fontsize=6.3, va="center")

    # Divider lines between role groups
    for boundary_role in ["LIVER_SECONDARY_INCOMPLETE", "EXPANDED_COMPLETE_FAMILY", "EXPANDED_SECONDARY_INCOMPLETE"]:
        idx = df.index[df["role"] == boundary_role]
        if len(idx):
            y_top = df.loc[idx[0], "y"] + 0.5
            ax.axhline(y_top, color="#d1d5db", linewidth=0.8, linestyle="--", zorder=0)

    from matplotlib.lines import Line2D
    legend_elems = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COMPLETE_SIG_COLOR, markeredgecolor=COMPLETE_SIG_COLOR, markersize=8,
               label="BAT (primary result)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor=COMPLETE_NS_COLOR, markersize=8,
               label="Complete family (n=8)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor=INCOMPLETE_COLOR, markersize=8,
               label="Liver (n=7, incomplete)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="white", markeredgecolor=INCOMPLETE_COLOR, markersize=8,
               label="Analogue (n=7, incomplete)"),
    ]
    ax.legend(handles=legend_elems, loc="upper center", fontsize=7.5, frameon=True, framealpha=0.95,
              edgecolor="#e5e7eb", ncol=4, bbox_to_anchor=(0.5, -0.08), bbox_transform=ax.transAxes,
              title="Marker key", title_fontsize=7.5)

    ax.set_xlim(-7, 12.5)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out_path = FIG_DIR / f"fig6_expanded_tissue_forest.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, facecolor="white", bbox_inches="tight")
        print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
