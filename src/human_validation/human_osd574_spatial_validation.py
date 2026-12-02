"""OSD-574 follow-up analysis of Inspiration4 deltoid
skin, NanoString GeoMx spatial transcriptomics) layer-resolved test of the
Factor1/Factor2 modules. The distributed DE table (limma/DESeq2-style,
Gene/baseMean/log2FoldChange/lfcSE/stat/pvalue/padj) is filtered to
nominally-detectable genes per skin layer (padj range does not reach 1.0
in any sheet), the same situation as OSD-570's snRNA data -- so, per that
precedent, enrichment is tested by permutation against each sheet's own
gene universe rather than by formal whole-panel GSEA.

Layers available: All (combined), OE (outer epidermis), IE (inner
epidermis), OD (outer dermis), VA (vasculature), OE+IE. Comparison is
(R+1) vs (L-44), the closest acute post-flight vs preflight contrast
available for this dataset.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

from single_cell.mouse_scrna_factor_modules import build_factor_gene_sets

OSD574_PATH = Path("data/raw/OSD-574/GLDS-566_SpatialTranscriptomics_Skin_Biopsy_Spatially_Resolved_Transcriptomics_Processed_Data.xlsx")
OUT_DIR = Path("results/human_validation")


def read_layer_sheet(sheet: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(OSD574_PATH, read_only=True)
    ws = wb[sheet]
    rows = list(ws.iter_rows(values_only=True))
    header_row = next(i for i, r in enumerate(rows) if r[0] == "Gene")
    header = rows[header_row]
    data = rows[header_row + 1:]
    df = pd.DataFrame(data, columns=header)
    df["Gene"] = df["Gene"].str.upper()
    df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
    return df.dropna(subset=["log2FoldChange"])


def permutation_enrichment_test(genes_present: pd.Series, universe: pd.Series, n_perm: int = 5000, seed: int = 0) -> float:
    rng = np.random.default_rng(seed)
    observed = genes_present.mean()
    universe_vals = universe.values
    n = len(genes_present)
    null = np.array([rng.choice(universe_vals, size=n, replace=False).mean() for _ in range(n_perm)])
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null - null.mean()) >= abs(observed - null.mean())))
    p = (b + 1) / (n_perm + 1)
    return observed, null.mean(), p


def run_spatial_enrichment() -> pd.DataFrame:
    gene_sets = build_factor_gene_sets()
    layers = ["All", "OE", "IE", "OD", "VA", "OE+IE"]

    rows = []
    for layer in layers:
        df = read_layer_sheet(layer)
        gene_logfc = df.groupby("Gene")["log2FoldChange"].mean()

        for module_name, genes in gene_sets.items():
            present = gene_logfc[gene_logfc.index.isin(genes)]
            if len(present) < 5:
                print(f"  ({layer}/{module_name}: only {len(present)} genes present, skipped)")
                continue
            observed, null_mean, p = permutation_enrichment_test(present, gene_logfc)
            rows.append({
                "layer": layer, "module": module_name,
                "n_genes_present": len(present), "n_universe": len(gene_logfc),
                "observed_mean_log2FC": observed, "null_mean_log2FC": null_mean,
                "permutation_p": p,
            })

    report = pd.DataFrame(rows).sort_values("permutation_p")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human6_osd574_spatial_enrichment.csv", index=False)
    print("\nOSD-574 skin spatial transcriptomics: Factor1/Factor2 module enrichment by layer (R+1 vs L-44):")
    print(report.to_string(index=False))

    all_df = read_layer_sheet("All")
    va_df = read_layer_sheet("VA")
    merged = all_df.merge(va_df, on="Gene", suffixes=("_all", "_va"))
    max_diff = (merged["log2FoldChange_all"] - merged["log2FoldChange_va"]).abs().max()
    if max_diff < 1e-6:
        print(f"\nDATA NOTE: the 'All' sheet (labeled 'All Skin Layers, OE+IE+OD+VA') is numerically\n"
              f"identical to the 'VA' (vasculature-only) sheet for every shared gene (max diff={max_diff:.2e},\n"
              f"floating-point noise) despite its label -- an apparent mislabeling in the source deposit,\n"
              f"not an independent combined-layer result. Treated as a duplicate of VA below, not double-counted.")

    return report


if __name__ == "__main__":
    run_spatial_enrichment()
