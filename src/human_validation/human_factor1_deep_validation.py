"""Deep Factor1 human validation using the prespecified priority order:
(1) Inspiration4 transcriptomics/proteomics GSEA-style enrichment of the
mouse Factor1 module, (2) plasma metabolomics markers, (3) VEGFA/HIF1A-
network serum proteins (extends the earlier Alamar longitudinal test),
(4) cell-type-specific enrichment (myeloid vs. T cell) mirroring the
mouse single-cell finding.

Reuses the exact Factor1_module/Factor2_module gene sets already built
and validated in `mouse_scrna_factor_modules.py` (HIF1A TRRUST targets +
Hallmark Hypoxia + Hallmark Glycolysis + Cholesterol Homeostasis/
Biosynthesis for Factor1; STAT1/STAT2/IRF9 TRRUST targets + Hallmark
Interferon Alpha/Gamma Response for Factor2) -- not a fresh, differently
curated list, so the human test is of the same object already
characterized in mouse.

Two different statistical approaches are used depending on what the
data actually support, not one blanket method:
  - OSD-571 plasma proteomics: the full, unfiltered ~1765-protein limma
    panel -- appropriate for genuine gseapy.prerank GSEA (whole-panel
    ranked list).
  - OSD-570 PBMC snRNA: Seurat's FindMarkers output is *pre-filtered* to
    |avg_log2FC|>=0.25 (declared in the sheet's own header note) -- this
    is not a whole-transcriptome ranked list, so formal GSEA's null
    model doesn't apply cleanly. Instead: a permutation test drawing
    random gene sets of the same size from the DE table's own gene
    universe (the only defensible background given what's actually
    published here), comparing the observed mean logFC of Factor-module
    genes against that null -- honest about the restricted background,
    not dressed up as full-genome GSEA.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd

from human_validation.human_validation_inspiration4 import read_de_sheet, OSD570_DIR, OSD571_DIR, OSD575_DIR
from single_cell.mouse_scrna_factor_modules import build_factor_gene_sets

OUT_DIR = Path("results/human_validation")
FIG_DIR = Path("figures")
PAPER_FIG_DIR = Path("paper/figures")

MYELOID_CELL_TYPES = ["CD14+ Monocyte", "CD16+ Monocyte", "Dendritic Cell"]
TCELL_CELL_TYPES = ["CD4+ T Cell", "CD8+ T Cell", "Other T Cell"]

EXTRA_ALAMAR_MARKERS = {
    "EPO": "epo_concentration_npq",
    "GDF15": "gdf15_concentration_npq",
    "FGF21": "fgf21_concentration_npq",
    "FTH1": "fth1_concentration_npq",
}
PREFLIGHT_TIMEPOINTS = {"L-92", "L-44", "L-3"}
POSTFLIGHT_TIMEPOINTS = {"R+1", "R+45", "R+82", "R+194"}


def proteomics_gsea() -> pd.DataFrame:
    import gseapy

    gene_sets = build_factor_gene_sets()
    path = OSD571_DIR / "GLDS-563_proteomics_Plasma_Proteomics_Processed_Data.xlsx"
    wb = openpyxl.load_workbook(path, read_only=True)

    rows = []
    for sheet in wb.sheetnames:
        df = read_de_sheet(path, sheet).dropna(subset=["logFC"])
        ranked = df.set_index("Gene")["logFC"].sort_values(ascending=False)
        ranked = ranked[~ranked.index.duplicated(keep="first")]
        print(f"\n{sheet}: {len(ranked)} proteins ranked by logFC")

        pre_res = gseapy.prerank(
            rnk=ranked, gene_sets=gene_sets, min_size=5, max_size=2000,
            permutation_num=1000, outdir=None, seed=0, threads=4, no_plot=True,
        )
        res_df = pre_res.res2d
        res_df["comparison"] = sheet
        rows.append(res_df)
        print(res_df[["Term", "NES", "NOM p-val", "FDR q-val"]].to_string(index=False))

    report = pd.concat(rows, ignore_index=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human4_proteomics_gsea.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'human4_proteomics_gsea.csv'}")
    return report


def permutation_enrichment_test(genes_present: pd.Series, universe: pd.Series, n_perm: int = 5000, seed: int = 0) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    observed = genes_present.mean()
    universe_vals = universe.values
    n = len(genes_present)
    null = np.array([rng.choice(universe_vals, size=n, replace=False).mean() for _ in range(n_perm)])
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null - null.mean()) >= abs(observed - null.mean())))
    p = (b + 1) / (n_perm + 1)
    return observed, null.mean(), p


def snrna_permutation_enrichment() -> pd.DataFrame:
    gene_sets = build_factor_gene_sets()
    path = OSD570_DIR / "GLDS-562_snRNA-Seq_PBMC_Gene_Expression_snRNA-seq_Processed_Data.xlsx"

    groups = {"PBMC_Pseudobulk": ["PBMC Pseudobulk"], "Myeloid": MYELOID_CELL_TYPES, "T_cell": TCELL_CELL_TYPES}
    rows = []
    for comparison in ["I4-FP1", "I4-FP2"]:
        df = read_de_sheet(path, comparison).dropna(subset=["avg_log2FC"])
        for group_name, cell_types in groups.items():
            sub = df[df["Cell Type"].isin(cell_types)]
            if sub.empty:
                continue
            gene_logfc = sub.groupby("Gene")["avg_log2FC"].mean()  # average across cell types in the group, per gene

            for module_name, genes in gene_sets.items():
                present = gene_logfc[gene_logfc.index.isin(genes)]
                if len(present) < 5:
                    print(f"  ({comparison}/{group_name}/{module_name}: only {len(present)} genes present, skipped)")
                    continue
                observed, null_mean, p = permutation_enrichment_test(present, gene_logfc)
                rows.append({
                    "comparison": comparison, "cell_group": group_name, "module": module_name,
                    "n_genes_present": len(present), "n_universe": len(gene_logfc),
                    "observed_mean_log2FC": observed, "null_mean_log2FC": null_mean,
                    "permutation_p": p,
                })

    report = pd.DataFrame(rows).sort_values("permutation_p")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human4_snrna_permutation_enrichment.csv", index=False)
    print("\nsnRNA DE permutation enrichment (background = this DE table's own filtered gene universe, declared limitation):")
    print(report.to_string(index=False))
    return report


def parse_sample_name(name: str) -> tuple[str, str]:
    parts = name.split("_")
    return parts[0], parts[-1]


def alamar_extended_markers() -> pd.DataFrame:
    from scipy import stats

    df = pd.read_csv(OSD575_DIR / "LSDS-8_Multiplex_serum.immune.AlamarPanel_TRANSFORMED.csv", encoding="utf-8-sig")
    sample_col = "Sample ID" if "Sample ID" in df.columns else "Sample Name"
    subjects, timepoints = zip(*df[sample_col].map(parse_sample_name))
    df = df.assign(subject=subjects, timepoint=timepoints)
    df["phase"] = df["timepoint"].map(lambda t: "preflight" if t in PREFLIGHT_TIMEPOINTS else ("postflight" if t in POSTFLIGHT_TIMEPOINTS else "other"))

    rows = []
    per_subject_rows = []
    for label, col in EXTRA_ALAMAR_MARKERS.items():
        if col not in df.columns:
            print(f"  (column not found for {label}: {col})")
            continue
        pre = df[df["phase"] == "preflight"].groupby("subject")[col].mean()
        post = df[df["phase"] == "postflight"].groupby("subject")[col].mean()
        common = pre.index.intersection(post.index)
        pre_c, post_c = pre.loc[common], post.loc[common]
        log2fc_per_subject = post_c - pre_c  # NPQ already log2-scale, per earlier convention
        try:
            _, wp = stats.wilcoxon(post_c, pre_c)
        except ValueError:
            wp = float("nan")
        rows.append({
            "analyte": label, "n_subjects": len(common),
            "mean_pre": pre_c.mean(), "mean_post": post_c.mean(),
            "mean_log2FC_postvpre": log2fc_per_subject.mean(),
            "per_subject_log2FC": "; ".join(f"{s}={v:.2f}" for s, v in log2fc_per_subject.items()),
            "wilcoxon_p_Nis4_exploratory": wp,
        })
        for subject in common:
            per_subject_rows.append({
                "analyte": label, "subject": subject,
                "pre": pre_c.loc[subject], "post": post_c.loc[subject],
                "log2FC_postvpre": log2fc_per_subject.loc[subject],
            })
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human4_alamar_extended_factor1_markers.csv", index=False)

    per_subject_report = pd.DataFrame(per_subject_rows)
    per_subject_report.to_csv(OUT_DIR / "human4_alamar_extended_per_subject.csv", index=False)

    print("\nExtended Alamar Factor1-relevant markers (EPO/GDF15/FGF21/FTH1), postflight vs preflight (N=4, exploratory):")
    print(report.to_string(index=False))
    return report, per_subject_report


def metabolomics_factor1_markers() -> pd.DataFrame:
    path = OSD571_DIR / "GLDS-563_metabolomics_Plasma_Metabolomics_Processed_Data.xlsx"
    wb = openpyxl.load_workbook(path, read_only=True)
    targets = ["Lactic Acid", "Cholesterol [M-H2O+H]+", "Pyruvate", "3-Phospho-Glycerate", "2-Phosphoglyceric Acid", "Glucose+Cl"]

    rows = []
    for sheet in wb.sheetnames:
        df = read_de_sheet(path, sheet)
        sub = df[df["ID"].isin(targets)]
        for _, r in sub.iterrows():
            rows.append({"comparison": sheet, "metabolite": r["ID"], "logFC": r["logFC"],
                         "P.Value": r["P.Value"], "adj.P.Val": r["adj.P.Val"]})
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human4_metabolomics_glycolysis_cholesterol.csv", index=False)
    print("\nGlycolysis intermediates + cholesterol, plasma metabolomics logFC (postflight vs preflight):")
    print(report.to_string(index=False))
    return report


def plot_summary(gsea_report: pd.DataFrame, snrna_report: pd.DataFrame, alamar_report: pd.DataFrame,
                  alamar_per_subject: pd.DataFrame, metab_report: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    ax = axes[0, 0]
    sub = gsea_report[gsea_report["comparison"] == "I4-FP2"].copy()
    sub["NES"] = pd.to_numeric(sub["NES"])
    sub["FDR q-val"] = pd.to_numeric(sub["FDR q-val"])
    colors = ["#166534" if q < 0.25 else "#9ca3af" for q in sub["FDR q-val"]]
    tick_labels0 = [f"{t}  (q={q:.3f})" for t, q in zip(sub["Term"], sub["FDR q-val"])]
    ax.barh(tick_labels0, sub["NES"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("NES (I4-FP2: all postflight vs preflight, n=4 astronauts)")
    ax.set_title("Plasma proteomics GSEA (full panel, 1765 proteins)\ngreen = FDR q<0.25")

    ax = axes[0, 1]
    # BH-correct across the full 12-test OSD-570 permutation family (both I4-FP1 and
    # I4-FP2 comparisons), not just the 6 shown here, so coloring reflects whether a
    # bar survives correction within its true declared test family -- not just its
    # own raw p<0.05, which previously colored a nominal-only result (e.g. Myeloid/
    # Factor2, raw p=0.015, family q=0.136) the same green as a genuinely adjusted
    # result elsewhere in this figure.
    from statsmodels.stats.multitest import multipletests
    full = snrna_report.copy()
    _, full["q_bh"], _, _ = multipletests(full["permutation_p"], method="fdr_bh")
    sub2 = full[full["comparison"] == "I4-FP2"].copy()
    sub2["label"] = sub2["cell_group"] + " / " + sub2["module"].str.replace("_module", "")
    sub2 = sub2.sort_values("observed_mean_log2FC")
    colors2 = ["#166534" if q < 0.05 else "#9ca3af" for q in sub2["q_bh"]]
    tick_labels2 = [f"{lbl}  (q={q:.3f})" for lbl, q in zip(sub2["label"], sub2["q_bh"])]
    ax.barh(tick_labels2, sub2["observed_mean_log2FC"], color=colors2)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("observed mean log2FC (I4-FP2, n=4 astronauts)")
    ax.set_title(f"PBMC snRNA: Factor1/2 module mean logFC by cell group\n"
                 f"green = BH q<0.05 within the full 12-test OSD-570 family (min q={full['q_bh'].min():.3f})\n"
                 f"-- none survive; raw nominal p<0.05 is not shown as significant here")

    ax = axes[1, 0]
    order = alamar_report.sort_values("mean_log2FC_postvpre")
    analyte_order = list(order["analyte"])
    y_positions = {a: y for y, a in enumerate(analyte_order)}
    rng = np.random.default_rng(0)
    for analyte in analyte_order:
        y0 = y_positions[analyte]
        vals = alamar_per_subject.loc[alamar_per_subject["analyte"] == analyte, "log2FC_postvpre"]
        jitter = rng.uniform(-0.12, 0.12, size=len(vals))
        ax.scatter(vals, np.full(len(vals), y0) + jitter, s=32, color="#b45309", edgecolor="black",
                   linewidth=0.4, alpha=0.85, zorder=3)
        ax.plot([vals.mean(), vals.mean()], [y0 - 0.22, y0 + 0.22], color="#b45309", linewidth=2.2, zorder=4)
    ax.set_yticks(range(len(analyte_order)), analyte_order)
    ax.axvline(0, color="black", linewidth=0.8)
    xmax10 = alamar_per_subject["log2FC_postvpre"].abs().max()
    for analyte in analyte_order:
        p = order.loc[order["analyte"] == analyte, "wilcoxon_p_Nis4_exploratory"].iloc[0]
        ax.text(xmax10 * 1.15, y_positions[analyte], f"Wilcoxon P={p:.3f}", va="center", fontsize=7)
    ax.set_xlim(-xmax10 * 1.15, xmax10 * 1.85)
    ax.set_xlabel("log2FC per astronaut (postflight vs preflight,\npoints=individual astronauts n=4, bar=mean)")
    ax.set_title("Extended Alamar panel: EPO/GDF15/FGF21/FTH1\n(HIF1A-network serum proteins)")

    ax = axes[1, 1]
    sub3 = metab_report[metab_report["comparison"] == "I4-FP1"].sort_values("logFC")
    colors3 = ["#166534" if p < 0.05 else "#9ca3af" for p in sub3["adj.P.Val"]]
    tick_labels3 = [f"{m}  (adj.p={p:.3f})" for m, p in zip(sub3["metabolite"], sub3["adj.P.Val"])]
    ax.barh(tick_labels3, sub3["logFC"], color=colors3)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("logFC (I4-FP1: acute R+1 vs preflight, n=4 astronauts)")
    ax.set_title("Plasma metabolomics: glycolysis + cholesterol\ngreen = adj.p<0.05")

    fig.suptitle("Cross-omic exploratory assessment of Factor 1 (Inspiration4): metabolic/hypoxia signature across omics layers", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    PAPER_FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "human_factor1_deep_validation_summary.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")
    for ext in ("pdf", "png"):
        paper_path = PAPER_FIG_DIR / f"suppfig_s2_human_factor1_deep.{ext}"
        fig.savefig(paper_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print(f"Wrote {paper_path}")


def run_deep_factor1_validation():
    print("=== Part 1: Factor1/2 GSEA on plasma proteomics (full panel) ===")
    gsea_report = proteomics_gsea()

    print("\n=== Part 2: Factor1/2 permutation enrichment on PBMC snRNA DE (overall + myeloid + T cell) ===")
    snrna_report = snrna_permutation_enrichment()

    print("\n=== Part 3: extended Alamar panel (EPO/GDF15/FGF21/FTH1) ===")
    alamar_report, alamar_per_subject = alamar_extended_markers()

    print("\n=== Part 4: metabolomics glycolysis + cholesterol markers ===")
    metab_report = metabolomics_factor1_markers()

    print("\n=== Part 5: summary figure ===")
    plot_summary(gsea_report, snrna_report, alamar_report, alamar_per_subject, metab_report)

    return gsea_report, snrna_report, alamar_report, alamar_per_subject, metab_report


if __name__ == "__main__":
    run_deep_factor1_validation()
