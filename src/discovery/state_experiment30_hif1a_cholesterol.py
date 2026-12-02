"""Discovery Project reframing -- HIF1A x cholesterol/lipid remodeling
link between the two dominant biological components of Factor 1.

Three parts:
  1. Correlate HIF1A's regulator-activity score against the two frozen
     cholesterol programs (Hallmark Cholesterol Homeostasis, Reactome
     Cholesterol Biosynthesis) in every tissue where both are measured,
     and against the data-driven SPC1 sparse-PCA component (Experiment
     11), which is itself dominated by Liver/BAT/WAT cholesterol
     programs. Reference regulators (SREBF1, SREBF2, PPARA, PPARG, LXR,
     NRF2) are scored the same way so HIF1A's association can be judged
     against the TFs classically known to control cholesterol synthesis,
     not in isolation.
  2. Gene-level overlap: HIF1A's own TRRUST mouse target genes vs. the
     frozen Cholesterol Homeostasis + Cholesterol Biosynthesis gene sets
     vs. the top Factor1(adaptation-score)-correlated genes in Liver
     (reusing Experiment 17's per-tissue ranked-list machinery, since
     Liver carries the strongest cholesterol loading in Experiment 11).
     This tests whether any individual genes plausibly sit on a direct
     HIF1A -> cholesterol-gene path, not just whether the two aggregate
     scores move together.
  3. A conceptual network figure (HIF1A -> SREBF2/LXR -> cholesterol
     remodeling) annotated with the actual correlation values and
     overlap counts computed in parts 1-2 -- not a schematic asserting a
     mechanism the data don't support.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from discovery.state_experiment14_regulators import fetch_trrust_targets
from discovery.state_experiment17_gene_enrichment import per_tissue_ranked_list

OUT_DIR = Path("results/state_matrix")
FIG_DIR = Path("figures")
SECONDARY_ATLAS_CONFIG = Path("config/secondary_atlas.json")

CHOLESTEROL_PROGRAMS = [
    "SEC::HALLMARK::Cholesterol Homeostasis",
    "SEC::REACTOME::Cholesterol Biosynthesis R-HSA-191273",
]
REFERENCE_REGULATORS = ["HIF1A", "SREBF1", "SREBF2", "PPARA", "PPARG", "LXR", "NRF2"]
FACTOR1_TOP_GENE_THRESHOLD = 0.4  # |corr| with adaptation state score, in Liver


def load_regulator_scores() -> pd.DataFrame:
    old = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    new = pd.read_csv(OUT_DIR / "experiment27_new_regulator_scores.csv")
    return pd.concat([old, new], ignore_index=True)


def correlate_regulators_vs_cholesterol() -> pd.DataFrame:
    regulator_scores = load_regulator_scores()
    secondary = pd.read_csv("results/pathway_scores/secondary_matrix.csv")
    sparsepca = pd.read_csv(OUT_DIR / "experiment11_sparsepca_scores.csv", index_col=0)

    rows = []
    for regulator in REFERENCE_REGULATORS:
        reg = regulator_scores[regulator_scores["regulator"] == regulator]
        if reg.empty:
            print(f"  (skip {regulator}: not scored)")
            continue
        for tissue in reg["tissue"].unique():
            reg_t = reg[reg["tissue"] == tissue].set_index("mouse")["score_z"]

            for program in CHOLESTEROL_PROGRAMS:
                chol = secondary[(secondary["tissue"] == tissue) & (secondary["program"] == program)]
                if chol.empty:
                    continue
                chol_s = chol.set_index("mouse")["score"]
                common = reg_t.index.intersection(chol_s.index)
                if len(common) < 5:
                    continue
                r = reg_t.loc[common].corr(chol_s.loc[common])
                rows.append({
                    "regulator": regulator, "tissue": tissue,
                    "cholesterol_program": program.replace("SEC::", ""),
                    "correlation": r, "n_mice": len(common),
                })

            common_spc = reg_t.index.intersection(sparsepca.index)
            r_spc1 = reg_t.loc[common_spc].corr(sparsepca.loc[common_spc, "SPC1"])
            rows.append({
                "regulator": regulator, "tissue": tissue,
                "cholesterol_program": "SPC1 (sparse-PCA composite)",
                "correlation": r_spc1, "n_mice": len(common_spc),
            })

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment30_regulator_cholesterol_correlations.csv", index=False)

    print("Regulator vs. cholesterol-program correlations (by |r|, top 20):")
    top = report.reindex(report["correlation"].abs().sort_values(ascending=False).index).head(20)
    print(top.to_string(index=False))

    print("\nMean |r| per regulator, across all tissues/programs tested:")
    summary = report.assign(abs_r=report["correlation"].abs()).groupby("regulator")["abs_r"].agg(["mean", "count"]).sort_values("mean", ascending=False)
    print(summary.round(3))
    return report


def gene_overlap_analysis() -> dict:
    trrust = fetch_trrust_targets()
    hif1a_targets = set(g.upper() for g in trrust.get("HIF1A mouse", []))

    atlas = json.loads(SECONDARY_ATLAS_CONFIG.read_text())
    cholesterol_genes = set()
    for program in CHOLESTEROL_PROGRAMS:
        key = program.replace("SEC::", "")
        cholesterol_genes.update(g.upper() for g in atlas[key]["genes"])

    adaptation_score = pd.read_csv(OUT_DIR / "experiment9_adaptation_state_score.csv", index_col=0)["adaptation_state_score"]
    liver_ranked = per_tissue_ranked_list("Liver", adaptation_score)
    factor1_liver_genes = set(liver_ranked[liver_ranked.abs() >= FACTOR1_TOP_GENE_THRESHOLD].index)

    hif1a_chol = sorted(hif1a_targets & cholesterol_genes)
    hif1a_factor1 = sorted(hif1a_targets & factor1_liver_genes)
    chol_factor1 = sorted(cholesterol_genes & factor1_liver_genes)
    triple = sorted(hif1a_targets & cholesterol_genes & factor1_liver_genes)

    print(f"\nHIF1A TRRUST mouse targets: {len(hif1a_targets)} genes")
    print(f"Cholesterol Homeostasis + Biosynthesis genes (union): {len(cholesterol_genes)} genes")
    print(f"Liver genes with |corr(adaptation score)| >= {FACTOR1_TOP_GENE_THRESHOLD}: {len(factor1_liver_genes)} genes")
    print(f"\nHIF1A targets (cap) Cholesterol genes: {len(hif1a_chol)} -> {hif1a_chol}")
    print(f"HIF1A targets (cap) Factor1-Liver genes: {len(hif1a_factor1)} -> {hif1a_factor1}")
    print(f"Cholesterol genes (cap) Factor1-Liver genes: {len(chol_factor1)} -> {chol_factor1}")
    print(f"Triple overlap (HIF1A (cap) Cholesterol (cap) Factor1-Liver): {len(triple)} -> {triple}")

    result = {
        "n_hif1a_targets": len(hif1a_targets),
        "n_cholesterol_genes": len(cholesterol_genes),
        "n_factor1_liver_genes": len(factor1_liver_genes),
        "hif1a_x_cholesterol": hif1a_chol,
        "hif1a_x_factor1_liver": hif1a_factor1,
        "cholesterol_x_factor1_liver": chol_factor1,
        "triple_overlap": triple,
    }
    pd.Series({k: (v if not isinstance(v, list) else "; ".join(v)) for k, v in result.items()}).to_csv(
        OUT_DIR / "experiment30_gene_overlaps.csv", header=["value"]
    )
    return result


def plot_network(corr_report: pd.DataFrame, overlap: dict) -> None:
    def best(regulator: str) -> tuple[str, float]:
        sub = corr_report[(corr_report["regulator"] == regulator) & (corr_report["cholesterol_program"] != "SPC1 (sparse-PCA composite)")]
        if sub.empty:
            return "n/a", float("nan")
        row = sub.loc[sub["correlation"].abs().idxmax()]
        return f"{row['tissue']}", row["correlation"]

    hif1a_tissue, hif1a_r = best("HIF1A")
    srebf2_tissue, srebf2_r = best("SREBF2")
    lxr_tissue, lxr_r = best("LXR")

    fig, ax = plt.subplots(figsize=(11, 7.5))
    ax.axis("off")

    boxes = {
        "HIF1A": (0.05, 0.68, 0.19, 0.20),
        "SREBF2 / LXR": (0.42, 0.68, 0.22, 0.20),
        "Cholesterol\nremodeling\n(Liver/BAT/WAT)": (0.78, 0.68, 0.19, 0.20),
    }
    for label, (x, y, w, h) in boxes.items():
        ax.add_patch(plt.Rectangle((x, y), w, h, fill=True, facecolor="#eef2ff", edgecolor="#3730a3", linewidth=1.5))
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=11, fontweight="bold")

    ax.annotate("", xy=(0.42, 0.78), xytext=(0.24, 0.78),
                arrowprops=dict(arrowstyle="->", lw=1.5, color="#3730a3"))
    ax.text(0.33, 0.90, f"HIF1A r={hif1a_r:.2f}\n(best: {hif1a_tissue})", ha="center", fontsize=9)

    ax.annotate("", xy=(0.78, 0.78), xytext=(0.64, 0.78),
                arrowprops=dict(arrowstyle="->", lw=1.5, color="#3730a3"))
    ax.text(0.71, 0.90, f"SREBF2 r={srebf2_r:.2f} ({srebf2_tissue})\nLXR r={lxr_r:.2f} ({lxr_tissue})",
            ha="center", fontsize=9)

    note = (
        f"Gene overlap (declared, not asserted mechanism):\n"
        f"HIF1A targets ({overlap['n_hif1a_targets']}) x Cholesterol genes ({overlap['n_cholesterol_genes']}): "
        f"{len(overlap['hif1a_x_cholesterol'])} genes -- {', '.join(overlap['hif1a_x_cholesterol']) or 'none'}\n\n"
        f"HIF1A targets x Factor1-top Liver genes ({overlap['n_factor1_liver_genes']}, |r|>={FACTOR1_TOP_GENE_THRESHOLD}): "
        f"{len(overlap['hif1a_x_factor1_liver'])} genes -- {', '.join(overlap['hif1a_x_factor1_liver']) or 'none'}\n\n"
        f"Triple overlap (HIF1A x Cholesterol x Factor1-Liver): "
        f"{len(overlap['triple_overlap'])} genes -- {', '.join(overlap['triple_overlap']) or 'none'}\n\n"
        f"Cholesterol genes x Factor1-top Liver genes: {len(overlap['cholesterol_x_factor1_liver'])} genes "
        f"(the cholesterol program itself is strongly Factor1-loaded in Liver; see text)"
    )
    ax.text(0.03, 0.55, note, ha="left", va="top", fontsize=8.5, wrap=True,
            bbox=dict(boxstyle="round", facecolor="#f9fafb", edgecolor="#9ca3af"))

    caveat = (
        "Caveat: correlations above are the single strongest of 18 tissue/program\n"
        "combinations tested per regulator (descriptive/exploratory, no permutation\n"
        "or multiple-testing correction) -- not a confirmatory battery like Experiment 18/26."
    )
    ax.text(0.5, 0.06, caveat, ha="center", va="bottom", fontsize=8, style="italic", color="#4b5563")

    ax.text(0.5, 0.97, "HIF1A -> cholesterol remodeling: data-derived summary (not a confirmed pathway)",
            ha="center", fontsize=12, fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "hif1a_cholesterol_network.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")


def run_hif1a_cholesterol_analysis():
    print("=== Part 1: regulator vs. cholesterol-program correlations ===")
    corr_report = correlate_regulators_vs_cholesterol()

    print("\n=== Part 2: gene-level overlap ===")
    overlap = gene_overlap_analysis()

    print("\n=== Part 3: network figure ===")
    plot_network(corr_report, overlap)

    return corr_report, overlap


if __name__ == "__main__":
    run_hif1a_cholesterol_analysis()
