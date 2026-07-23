"""Regenerates paper/figures/fig3_factor1_mechanism.png (Fig. 3), Panel B
only, using the gene-overlap-corrected mTORC1 nested regression
(Experiment 33) instead of the original, overlap-confounded regression
(Experiment 32). The original Panel B colored the white adipose tissue
bar green (p<0.05) using a signature that shares 20 of 85 genes with the
cholesterol program it was being tested against; once those genes are
removed and the analysis repeated, no tissue is even nominally
significant (Results), so no bar should be colored as if the finding
survived.

Run directly:
    python src/plot_fig3_corrected.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

OUT_DIR = Path("results/state_matrix")
FIG_DIR = Path("paper/figures")


def main():
    a1 = pd.read_csv(OUT_DIR / "experiment32_analysis1_mtorc1_vs_factor1.csv")
    a2_reduced = pd.read_csv(OUT_DIR / "experiment33_nested_regression_reduced.csv")
    a3 = pd.read_csv(OUT_DIR / "experiment32_analysis3_upstream_regulators.csv")
    a4 = pd.read_csv(OUT_DIR / "experiment32_analysis4_immune_connection.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15, 11))

    ax = axes[0, 0]
    order = a1.sort_values("r_mTORC1_vs_Factor1")
    ax.barh(order["tissue"], order["r_mTORC1_vs_Factor1"], color="#166534")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("r (mTORC1 vs Factor1)")
    ax.set_title("Analysis 1: mTORC1 signaling tracks Factor1\n(strongest in adipose tissue + Liver)")

    ax = axes[0, 1]
    order2 = a2_reduced.sort_values("delta_R2_from_mTORC1_reduced")
    # None survive BH correction after the gene-overlap-corrected reanalysis (Results);
    # color uniformly gray rather than implying any tissue remains significant.
    ax.barh(order2["tissue"], order2["delta_R2_from_mTORC1_reduced"], color="#9ca3af")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("delta R^2 from adding mTORC1 (gene-overlap-corrected) to HIF1A+SREBF2 model")
    ax.set_title("Analysis 2 (corrected): mTORC1's unique contribution\nafter removing 20 genes shared with cholesterol signature\n"
                  "-- no tissue nominally significant (all raw p>0.11, all BH q>0.34)")

    ax = axes[1, 0]
    pivot = a3.pivot_table(index="upstream_candidate", columns="tissue", values="r_vs_mTORC1")
    im = ax.imshow(pivot.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pivot.columns)), pivot.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pivot.index)), pivot.index)
    ax.set_title("Analysis 3: upstream candidates vs. mTORC1\n(DDIT4/TSC2/RHEB/AKT pathway, r per tissue)")
    fig.colorbar(im, ax=ax, label="r vs mTORC1", fraction=0.046)

    ax = axes[1, 1]
    pivot2 = a4.pivot_table(index="immune_marker", columns="tissue", values="r_vs_mTORC1")
    im2 = ax.imshow(pivot2.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pivot2.columns)), pivot2.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pivot2.index)), pivot2.index)
    ax.set_title("Analysis 4: mTORC1 vs. immune axis\n(STAT1/NFkB/Factor2, r per tissue)")
    fig.colorbar(im2, ax=ax, label="r vs mTORC1", fraction=0.046)

    fig.suptitle("mTORC1: a tested candidate bridge that did not survive gene-overlap-controlled sensitivity analysis",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "fig3_factor1_mechanism.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out_path)


if __name__ == "__main__":
    main()
