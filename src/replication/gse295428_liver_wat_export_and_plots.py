"""Companion to gse295428_liver_wat_crossmission_test.py: exports the
full per-animal data table (liver score, each WAT depot score, age,
flight group, QC cell counts, per-animal leave-one-out estimates) and
per-depot scatterplots (SCAT labeled primary, GAT/MAT secondary).

Does not recompute or change any statistic from the locked crossmission
test -- reuses its exact functions so the exported table and plots
describe precisely the same analysis already reported.

Run directly (after gse295428_liver_wat_crossmission_test.py):
    python src/replication/gse295428_liver_wat_export_and_plots.py
"""

__author__ = "Alexander Rahman"
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from replication.gse295428_liver_wat_crossmission_test import (
    PRIMARY_DEPOT,
    SECONDARY_DEPOTS,
    build_paired_tech_pc1,
    genuine_lomo,
    load_covariates,
    load_gene_lists,
    load_technical_ncells,
    load_tissue_counts,
    residualize,
    score_gene_set_ssgsea,
)

OUT_DIR = Path("results/gse295428_replication")


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()

    liver_counts = load_tissue_counts("Liver")
    liver_score = score_gene_set_ssgsea(liver_counts, hypoxia_genes, "Hypoxia")
    liver_ncells = load_technical_ncells("Liver")

    depot_scores, depot_ncells = {}, {}
    for depot in [PRIMARY_DEPOT] + SECONDARY_DEPOTS:
        counts = load_tissue_counts(depot)
        depot_scores[depot] = score_gene_set_ssgsea(counts, nfkb_genes, "NFKB1_RELA_targets")
        depot_ncells[depot] = load_technical_ncells(depot)

    common = sorted(set(liver_score.index) & set.intersection(*[set(s.index) for s in depot_scores.values()]))

    cov = load_covariates("Liver", common)
    table = pd.DataFrame({
        "animal_id": common,
        "treatment": cov["treatment"].values,
        "age": cov["age"].values,
        "liver_hypoxia_score": liver_score.loc[common].values,
        "liver_n_cells_final": liver_ncells.loc[common].values,
    })
    for depot in [PRIMARY_DEPOT] + SECONDARY_DEPOTS:
        table[f"{depot}_nfkb1_rela_score"] = depot_scores[depot].loc[common].values
        table[f"{depot}_n_cells_final"] = depot_ncells[depot].loc[common].values

    liver_cov = load_covariates("Liver", common)
    for depot in [PRIMARY_DEPOT] + SECONDARY_DEPOTS:
        # Full-sample residuals: for the scatter plot's display only (a single
        # descriptive view of the relationship), not for inference -- the
        # genuine, refit-per-exclusion LOMO below is the one that matters for
        # any stability claim, and is not derived from these display residuals.
        tech_pc1 = build_paired_tech_pc1(liver_ncells, depot_ncells[depot], common)
        cov_df = pd.DataFrame({
            "is_spaceflight": (cov["treatment"] == "spaceflight").astype(float).values,
            "age": cov["age"].astype(float).values,
            "tech_pc1": tech_pc1.loc[common].values,
        }, index=common)
        x_resid = residualize(liver_score.loc[common], cov_df)
        y_resid = residualize(depot_scores[depot].loc[common], cov_df)
        table[f"{depot}_liver_hypoxia_residual"] = x_resid
        table[f"{depot}_nfkb1_rela_residual"] = y_resid

        # Genuine LOMO: rebuilds the paired technical PC1 and refits both
        # covariate models on the remaining animals for every exclusion --
        # reuses the exact corrected function from the locked test itself.
        lomo = genuine_lomo(liver_score, depot_scores[depot], liver_ncells, depot_ncells[depot], common, liver_cov)
        lomo_df = pd.DataFrame(lomo["per_animal"]).rename(columns={"r": "r_without_this_animal"})
        lomo_df.to_csv(OUT_DIR / f"liver_wat_crossmission_lomo_{depot}.csv", index=False)

    table.to_csv(OUT_DIR / "liver_wat_crossmission_per_animal_table.csv", index=False)
    print(f"Wrote {OUT_DIR / 'liver_wat_crossmission_per_animal_table.csv'} ({len(table)} animals)")
    for depot in [PRIMARY_DEPOT] + SECONDARY_DEPOTS:
        print(f"Wrote {OUT_DIR / f'liver_wat_crossmission_lomo_{depot}.csv'}")

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharex=True)
    depot_labels = {PRIMARY_DEPOT: f"{PRIMARY_DEPOT} (PRIMARY, prespecified)"}
    for d in SECONDARY_DEPOTS:
        depot_labels[d] = f"{d} (secondary)"

    for ax, depot in zip(axes, [PRIMARY_DEPOT] + SECONDARY_DEPOTS):
        x = table[f"{depot}_liver_hypoxia_residual"]
        y = table[f"{depot}_nfkb1_rela_residual"]
        colors = ["tab:red" if t == "spaceflight" else "tab:blue" for t in table["treatment"]]
        markers = ["o" if a == 3 else "s" for a in table["age"]]
        for xi, yi, c, m, aid in zip(x, y, colors, markers, table["animal_id"]):
            ax.scatter(xi, yi, c=c, marker=m, s=90, edgecolors="black", linewidths=0.8, zorder=3)
        r = np.corrcoef(x, y)[0, 1]
        slope, intercept = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 20)
        ax.plot(xs, slope * xs + intercept, color="grey", linewidth=1, linestyle="--", zorder=2)
        ax.axhline(0, color="lightgrey", linewidth=0.5)
        ax.axvline(0, color="lightgrey", linewidth=0.5)
        ax.set_title(f"{depot_labels[depot]}\nr={r:.3f} (residualized on treatment+age+tech PC1)")
        ax.set_xlabel("Liver Hypoxia residual")
    axes[0].set_ylabel("WAT-depot NFKB1/RELA residual")

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="tab:blue", markeredgecolor="black", label="Ground control, age 3"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="tab:blue", markeredgecolor="black", label="Ground control, age 8"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="tab:red", markeredgecolor="black", label="Spaceflight, age 3"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="tab:red", markeredgecolor="black", label="Spaceflight, age 8"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("GSE295428 (RR-8): Liver Hypoxia vs. WAT-depot NFKB1/RELA, per animal (n=7)", fontweight="bold")
    fig.tight_layout(rect=[0, 0.05, 1, 0.95])
    for ext in ("pdf", "png"):
        out_path = OUT_DIR / f"liver_wat_crossmission_scatter.{ext}"
        fig.savefig(out_path, dpi=200 if ext == "png" else None, bbox_inches="tight")
        print(f"Wrote {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    main()
