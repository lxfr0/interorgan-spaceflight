"""Regenerates paper/figures/fig4_hif1a_cholesterol_coordination.png (Fig. 4).

The original figure depicted mTORC1 as a green "candidate coordination"
node bridging HIF1A and cholesterol, listing the 20 shared genes as
supporting evidence for the gene-level overlap arrow without flagging
that those same shared genes confound the correlational evidence for
the same arrow. Experiment 33 (gene-overlap-corrected reanalysis) found
the regression evidence does not survive removing those genes and
retesting (p: 0.029 -> 0.178; BH q=0.355), and that the residual
correlation is driven by ground animals, not flight animals. This
version restyles the mTORC1 node as a rejected hypothesis and states
that result plainly.

Run directly:
    python src/figures/plot_fig4_corrected.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

OUT_DIR = Path("results/state_matrix")
FIG_DIR = Path("paper/figures")


def main():
    mediation_report = pd.read_csv(OUT_DIR / "experiment31_mediation_test.csv")
    pathway_overlap_report = pd.read_csv(OUT_DIR / "experiment31_pathway_proxy_gene_overlap.csv")

    mtor_wat = mediation_report[(mediation_report["candidate"] == "mTORC1_signaling") & (mediation_report["tissue"] == "white adipose tissue")].iloc[0]
    mtor_bat = mediation_report[(mediation_report["candidate"] == "mTORC1_signaling") & (mediation_report["tissue"] == "brown adipose tissue")].iloc[0]
    ampk_bat = mediation_report[(mediation_report["candidate"] == "AMPK_signaling") & (mediation_report["tissue"] == "brown adipose tissue")].iloc[0]
    ppara_shrinkage = mediation_report[mediation_report["candidate"] == "PPARA"]["pct_shrinkage"]

    mtor_overlap_n = pathway_overlap_report[pathway_overlap_report["pathway_proxy"] == "mTORC1_signaling"]["n_cholesterol_overlap"].iloc[0]
    ampk_overlap_n = pathway_overlap_report[pathway_overlap_report["pathway_proxy"] == "AMPK_signaling"]["n_cholesterol_overlap"].iloc[0]

    fig, ax = plt.subplots(figsize=(12, 11.5))
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.text(0.5, 0.97, "HIF1A and cholesterol are coordinated programs; mTORC1 is a rejected bridge hypothesis",
            ha="center", fontsize=12.5, fontweight="bold")

    top_box = (0.32, 0.86, 0.36, 0.08)
    ax.add_patch(plt.Rectangle(top_box[:2], top_box[2], top_box[3], facecolor="#f3f4f6", edgecolor="#374151", linewidth=1.5))
    ax.text(top_box[0] + top_box[2] / 2, top_box[1] + top_box[3] / 2, "Whole-organism adaptation state\n(Factor1, MOFA+)",
            ha="center", va="center", fontsize=10, fontweight="bold")

    hif1a_box = (0.05, 0.63, 0.24, 0.11)
    chol_box = (0.71, 0.63, 0.24, 0.11)
    for box, label, color in [
        (hif1a_box, "HIF1A axis\n(hypoxia / stress)", "#eef2ff"),
        (chol_box, "SREBF2 / Cholesterol axis\n(Liver r=0.86-0.92)", "#fef3c7"),
    ]:
        ax.add_patch(plt.Rectangle(box[:2], box[2], box[3], facecolor=color, edgecolor="#374151", linewidth=1.5))
        ax.text(box[0] + box[2] / 2, box[1] + box[3] / 2, label, ha="center", va="center", fontsize=10, fontweight="bold")

    ax.annotate("", xy=(hif1a_box[0] + hif1a_box[2] * 0.7, hif1a_box[1] + hif1a_box[3]), xytext=(0.42, top_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#374151"))
    ax.annotate("", xy=(chol_box[0] + chol_box[2] * 0.3, chol_box[1] + chol_box[3]), xytext=(0.58, top_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#374151"))

    # mTORC1 node restyled: rejected hypothesis, not a confirmed bridge
    mtor_box = (0.34, 0.42, 0.32, 0.12)
    ax.add_patch(plt.Rectangle(mtor_box[:2], mtor_box[2], mtor_box[3], facecolor="#fef2f2", edgecolor="#991b1b", linewidth=2))
    ax.text(mtor_box[0] + mtor_box[2] / 2, mtor_box[1] + mtor_box[3] * 0.62, "mTORC1 signaling",
            ha="center", va="center", fontsize=11, fontweight="bold", color="#991b1b")
    ax.text(mtor_box[0] + mtor_box[2] / 2, mtor_box[1] + mtor_box[3] * 0.28, "tested bridge hypothesis -- not supported",
            ha="center", va="center", fontsize=9, style="italic", color="#991b1b")

    ax.annotate("", xy=(mtor_box[0] + mtor_box[2] * 0.35, mtor_box[1] + mtor_box[3]), xytext=(hif1a_box[0] + hif1a_box[2] * 0.8, hif1a_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#9ca3af", linestyle="dashed"))
    ax.text(0.22, 0.56, "r=-0.58 (WAT), -0.50 (BAT)\n(association only)", ha="center", fontsize=8)

    ax.annotate("", xy=(chol_box[0] + chol_box[2] * 0.2, chol_box[1]), xytext=(mtor_box[0] + mtor_box[2] * 0.65, mtor_box[1] + mtor_box[3]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#9ca3af", linestyle="dashed"))
    ax.text(0.78, 0.56, f"raw r=0.75 (WAT) -- but shares\n{mtor_overlap_n}/85 genes with the\ncholesterol signature itself", ha="center", fontsize=8)

    corrected_note = (
        "Gene-overlap-corrected reanalysis (removing the 20 genes mTORC1 shares with the cholesterol signature,\n"
        "then re-scoring and re-testing): the white adipose tissue regression result is no longer even nominally\n"
        "significant (nested-regression p: 0.029 -> 0.178; BH q=0.355 across six tissues). The residual raw\n"
        "correlation drops from r=0.66 to r=0.51 and is driven by ground animals (r=0.49), not flight animals\n"
        "(r=0.08) -- the opposite pattern a flight-induced coordinating mechanism would predict."
    )
    ax.text(0.5, 0.325, corrected_note, ha="center", va="top", fontsize=8.5,
            bbox=dict(boxstyle="round", facecolor="#fef2f2", edgecolor="#991b1b"))

    secondary_note = (
        f"Other candidates screened (also not supported as bridges):\n"
        f"AMPK signaling -- BAT-specific mediation ({ampk_bat['pct_shrinkage']:.0f}% shrinkage) but {ampk_overlap_n} shared genes with cholesterol set (activity-level only).\n"
        f"PPARA -- present in every tissue tested but modest mediation everywhere ({ppara_shrinkage.min():.0f}-{ppara_shrinkage.max():.0f}% shrinkage); only 2 shared genes (LPL, TRIB3).\n"
        f"FOXO -- not supported as a bridge (~0% or negative shrinkage), despite a nominal 4-gene TRRUST overlap that does not manifest statistically."
    )
    ax.text(0.5, 0.175, secondary_note, ha="center", va="top", fontsize=8,
            bbox=dict(boxstyle="round", facecolor="#f9fafb", edgecolor="#9ca3af"))

    caveat = (
        "HIF1A and cholesterol remain two distinct, coordinated components of Factor 1 (Results); this figure shows\n"
        "only that mTORC1 does not statistically explain that coordination once gene overlap is controlled for. All\n"
        "relationships shown are correlational, bulk-tissue, and not based on any perturbation experiment."
    )
    ax.text(0.5, 0.02, caveat, ha="center", va="bottom", fontsize=7.5, style="italic", color="#4b5563")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out_path = FIG_DIR / f"fig4_hif1a_cholesterol_coordination.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print("Wrote", out_path)
    plt.close(fig)


if __name__ == "__main__":
    main()
