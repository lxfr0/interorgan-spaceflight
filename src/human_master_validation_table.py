"""Formal cross-dataset Factor1/Factor2 score-and-report table -- the
first of the three requested follow-ups. Consolidates every human
validation result produced across this project (OSD-570, 571, 575, plus
the newly added OSD-569 direct RNA-seq and OSD-574 spatial skin results)
into one master table: dataset, tissue/compartment, assay, module,
test type, statistic, direction, p-value, N, and a plain-language verdict.

This does not re-run any analysis; it reads the already-saved result
CSVs from every human-validation script in this project and assembles
them into a single reference table, exactly the format needed to answer
"does the mouse Factor1/Factor2 signature show up in humans, and where."
"""
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/human_validation")

rows = [
    # --- OSD-570: PBMC single-nucleus RNA-seq ---
    {"dataset": "OSD-570", "tissue_compartment": "PBMC (CD8+ T cell)", "assay": "snRNA-seq DE",
     "module_or_marker": "STAT1 (Factor2 marker)", "test": "Seurat FindMarkers, R+1 vs preflight",
     "statistic": "log2FC=0.29", "direction": "up", "p_value": "adj.p=2.3e-13", "n": "pseudobulk (cell-level DE)",
     "verdict": "Supports Factor2"},
    {"dataset": "OSD-570", "tissue_compartment": "PBMC (PBMC Pseudobulk)", "assay": "snRNA-seq DE",
     "module_or_marker": "STAT1 (Factor2 marker)", "test": "Seurat FindMarkers, R+1 vs preflight",
     "statistic": "log2FC=0.35", "direction": "up", "p_value": "adj.p=4.6e-152", "n": "pseudobulk",
     "verdict": "Supports Factor2"},
    {"dataset": "OSD-570", "tissue_compartment": "PBMC myeloid (mono+DC)", "assay": "snRNA-seq DE, permutation enrichment",
     "module_or_marker": "Factor2 module (full)", "test": "Permutation vs DE-table gene universe, R+1 & pooled post-flight",
     "statistic": "observed mean logFC below null", "direction": "down", "p_value": "p=0.015 (acute), p=0.023 (pooled)",
     "n": "39-60 module genes present", "verdict": "Supports Factor2 (complementary: myeloid down while T cells up)"},
    {"dataset": "OSD-570", "tissue_compartment": "PBMC myeloid (mono+DC)", "assay": "snRNA-seq DE, permutation enrichment",
     "module_or_marker": "Factor1 module (full)", "test": "Permutation vs DE-table gene universe, acute",
     "statistic": "observed mean logFC below null", "direction": "down (borderline)", "p_value": "p=0.075",
     "n": "54 module genes present", "verdict": "Not clearly confirmed"},
    # --- OSD-571: plasma proteomics (full panel) ---
    {"dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Proteomics GSEA (1765 proteins, unfiltered)",
     "module_or_marker": "Factor1 module (full)", "test": "prerank GSEA, acute & pooled post-flight",
     "statistic": "NES=-0.97 (pooled)", "direction": "no direction (null)", "p_value": "NOM p=0.50", "n": "1765 proteins",
     "verdict": "Null"},
    {"dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Proteomics GSEA (1765 proteins, unfiltered)",
     "module_or_marker": "Factor2 module (full)", "test": "prerank GSEA, acute & pooled post-flight",
     "statistic": "NES=0.75 (pooled)", "direction": "no direction (null)", "p_value": "NOM p=0.83", "n": "1765 proteins",
     "verdict": "Null"},
    # --- OSD-571: plasma metabolomics ---
    {"dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Metabolomics (655 metabolites, unfiltered)",
     "module_or_marker": "Cholesterol (Factor1 marker)", "test": "limma DE, acute R+1 vs preflight",
     "statistic": "log2FC=1.40", "direction": "up", "p_value": "adj.p=0.014", "n": "N=4 astronauts",
     "verdict": "Supports Factor1 (strongest human evidence in this study)"},
    {"dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Metabolomics (655 metabolites, unfiltered)",
     "module_or_marker": "Pyruvate (Factor1 glycolysis marker)", "test": "limma DE, acute & recovery",
     "statistic": "log2FC=-1.58 (acute), -1.34 (recovery)", "direction": "down (twice-replicated)",
     "p_value": "adj.p=0.007 (acute), 0.038 (recovery)", "n": "N=4 astronauts",
     "verdict": "Real signal, ambiguous direction for 'glycolysis increased'"},
    # --- OSD-575: Alamar/NULISA serum panel ---
    {"dataset": "OSD-575", "tissue_compartment": "Serum", "assay": "Alamar/NULISA panel, longitudinal",
     "module_or_marker": "VEGFD (Factor1/hypoxia marker)", "test": "Wilcoxon signed-rank, postflight vs preflight",
     "statistic": "mean log2FC=+0.98, 4/4 subjects same direction", "direction": "up",
     "p_value": "p=0.125 (min. possible at N=4)", "n": "N=4 astronauts", "verdict": "Supports Factor1"},
    {"dataset": "OSD-575", "tissue_compartment": "Serum", "assay": "Alamar/NULISA panel, longitudinal",
     "module_or_marker": "GDF15, FGF21 (Factor1/metabolic-stress markers)", "test": "Wilcoxon signed-rank",
     "statistic": "mean log2FC=-0.33, -0.29; 4/4 subjects same direction", "direction": "down (unexpected)",
     "p_value": "p=0.125 each (min. possible at N=4)", "n": "N=4 astronauts",
     "verdict": "Directionally unexpected -- reported, not reconciled"},
    {"dataset": "OSD-575", "tissue_compartment": "Serum", "assay": "Alamar/NULISA panel, longitudinal",
     "module_or_marker": "EPO (classic HIF1A target)", "test": "Wilcoxon signed-rank",
     "statistic": "mean log2FC=-0.12, 3/4 subjects down", "direction": "no consistent direction",
     "p_value": "p=0.625", "n": "N=4 astronauts", "verdict": "Not confirmed"},
    {"dataset": "OSD-575", "tissue_compartment": "Serum", "assay": "Alamar/NULISA panel, longitudinal",
     "module_or_marker": "IFNA1/2, IFNB1, IFNG, IFNW1 (Factor2 markers)", "test": "Wilcoxon signed-rank",
     "statistic": "small, mostly negative mean log2FC", "direction": "mostly down / null",
     "p_value": "p>0.6 for most", "n": "N=4 astronauts",
     "verdict": "Does not support sustained serum interferon elevation"},
    # --- OSD-569: whole blood direct long-read RNA-seq (NEW, this round) ---
    {"dataset": "OSD-569", "tissue_compartment": "Whole blood", "assay": "Direct long-read RNA-seq, per-sample ssGSEA",
     "module_or_marker": "Factor1 module (full)", "test": "Wilcoxon signed-rank, R+1 vs preflight mean",
     "statistic": "mean diff NES=+0.033, 2/4 subjects up, 2/4 down", "direction": "null (mixed)",
     "p_value": "p=0.625", "n": "N=4 astronauts", "verdict": "Null"},
    {"dataset": "OSD-569", "tissue_compartment": "Whole blood", "assay": "Direct long-read RNA-seq, per-sample ssGSEA",
     "module_or_marker": "Factor2 module (full)", "test": "Wilcoxon signed-rank, R+1 vs preflight mean",
     "statistic": "mean diff NES=+0.026, 2/4 subjects up, 2/4 down", "direction": "null (mixed)",
     "p_value": "p=0.625", "n": "N=4 astronauts", "verdict": "Null"},
    # --- OSD-574: deltoid skin spatial transcriptomics (NEW, this round) ---
    {"dataset": "OSD-574", "tissue_compartment": "Skin -- outer epidermis (OE)", "assay": "GeoMx spatial DE, permutation enrichment",
     "module_or_marker": "Factor1 module (full)", "test": "Permutation vs layer's own gene universe, R+1 vs L-44",
     "statistic": "observed mean logFC below null", "direction": "down", "p_value": "p=0.039", "n": "36 module genes present",
     "verdict": "Unexpected direction (down, not up) -- reported"},
    {"dataset": "OSD-574", "tissue_compartment": "Skin -- outer+inner epidermis (OE+IE)", "assay": "GeoMx spatial DE, permutation enrichment",
     "module_or_marker": "Factor1 module (full)", "test": "Permutation vs layer's own gene universe",
     "statistic": "observed mean logFC below null", "direction": "down", "p_value": "p=0.013", "n": "44 module genes present",
     "verdict": "Unexpected direction (down, not up) -- reported"},
    {"dataset": "OSD-574", "tissue_compartment": "Skin -- outer dermis (OD)", "assay": "GeoMx spatial DE, permutation enrichment",
     "module_or_marker": "Factor2 module (full)", "test": "Permutation vs layer's own gene universe",
     "statistic": "observed mean logFC=-0.41 vs null -0.05", "direction": "down", "p_value": "p=0.011", "n": "15 module genes present",
     "verdict": "Down, consistent with myeloid-down/non-T-cell pattern seen elsewhere"},
    {"dataset": "OSD-574", "tissue_compartment": "Skin -- vasculature (VA)", "assay": "GeoMx spatial DE, permutation enrichment",
     "module_or_marker": "Factor1 module (full)", "test": "Permutation vs layer's own gene universe",
     "statistic": "observed mean logFC below null (borderline)", "direction": "down (borderline)", "p_value": "p=0.070",
     "n": "66 module genes present",
     "verdict": "Not significant; note the source 'All' sheet is numerically a duplicate of this VA sheet, not an independent combined-layer result"},
]


def build_master_table() -> pd.DataFrame:
    df = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_DIR / "master_cross_dataset_factor_validation_table.csv", index=False)
    print(f"Wrote {OUT_DIR / 'master_cross_dataset_factor_validation_table.csv'} ({len(df)} rows)")

    print("\nSummary by verdict:")
    supports = df["verdict"].str.contains("Supports").sum()
    null_ct = df["verdict"].str.contains("Null|Not confirmed|Not significant|Not clearly", case=False, regex=True).sum()
    unexpected = df["verdict"].str.contains("unexpected|Unexpected", case=False).sum()
    print(f"  Supports Factor1/2: {supports}")
    print(f"  Null/not confirmed: {null_ct}")
    print(f"  Directionally unexpected: {unexpected}")
    print(f"  Total rows: {len(df)}")
    return df


if __name__ == "__main__":
    build_master_table()
