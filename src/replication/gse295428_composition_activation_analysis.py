"""LOCKED, EXPLORATORY -- per config/gse295428_composition_activation_spec.json.
Three sub-analyses, each its own pair of Holm families (SCAT/GAT kept separate
throughout, matching every other test in this thread):

  A. Liver cell-type localization: which LIVER cell type's Hypoxia pseudobulk
     score correlates with the (unchanged, whole-tissue) SCAT/GAT NFKB1_RELA
     score -- more informative for the eventual secretome/receptor search
     than a further WAT-side test.
  B. WAT activation family, EXPANDED: the same per-cell-type NFKB1_RELA-vs-
     Liver-Hypoxia test already run for macrophage_monocyte/lymphoid
     (celltype_localization_REAL_ANNOTATIONS_report.json), now run across
     EVERY eligible author-annotated WAT cell type, including
     mesenchymal_stem_cell as an explicit non-adipocyte exploratory category.
  C. WAT composition family: does the relative ABUNDANCE (proportion of
     total annotated cells) of a WAT cell type itself correlate with Liver
     Hypoxia, independent of that cell type's own NFKB1/RELA activity level
     (which sub-analysis B already tests).

Cell-type eligibility (>=10 cells in >=4 of that tissue's animals) is
determined mechanically from celltype_cell_counts_{tissue}.csv -- never
hardcoded -- so the family membership is a consequence of the rule plus
whatever Grandke et al. actually annotated, not a curated list.

Do NOT add this analysis, or any number from it, to any manuscript file.

Run directly (after Liver.rds/SCAT.rds/GAT.rds have all been through
src/r/extract_celltype_pseudobulk.R):
    python src/replication/gse295428_composition_activation_analysis.py
"""

__author__ = "Alexander Rahman"
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from common.freedman_lane import freedman_lane_exact_unrestricted
from replication.gse295428_celltype_localization import genuine_lomo_celltype, residualize, test_one_celltype
from replication.gse295428_liver_wat_crossmission_test import load_covariates, load_gene_lists, load_tissue_counts, score_gene_set_ssgsea

IN_DIR = Path("results/gse295428_replication/real_annotation_celltype")
OUT_DIR = Path("results/gse295428_replication/real_annotation_celltype")
SPEC_PATH = Path("config/gse295428_composition_activation_spec.json")
MANIFEST_PATH = Path("results/gse295428_replication/sample_manifest.csv")

MIN_CELLS = 10
# Every test in this file fits intercept + is_spaceflight + age + predictor =
# 4 parameters. MIN_ANIMALS=4 would let n=4 pass eligibility, giving exactly
# 0 residual degrees of freedom -- not merely underpowered but mechanically
# degenerate (observed on Liver's "monocyte" category: ZeroDivisionError in
# _partial_r_from_t, t_stat**2/(t_stat**2+0)). Raised to 5 so every eligible
# category has >=1 residual df, matching the same class of degenerate-df bug
# already caught once before in this project's PC1-sensitivity check.
MIN_ANIMALS = 5
WAT_TISSUES = ["SCAT", "GAT"]  # SCAT primary, GAT secondary throughout


def safe_name(category: str) -> str:
    """Exact Python equivalent of the R extraction script's
    gsub("[^A-Za-z0-9]+", "_", ct) -- verified by listing actual files on
    disk (e.g. "T cell (proliferating)" -> "T_cell_proliferating_",
    "Kupffer cell/endothelial cell" -> "Kupffer_cell_endothelial_cell")."""
    return re.sub(r"[^A-Za-z0-9]+", "_", category)


def determine_eligible_categories(tissue: str) -> list[str]:
    df = pd.read_csv(IN_DIR / f"celltype_cell_counts_{tissue}.csv")
    df = df[df["category"].str.startswith("ALLTYPES_")].copy()
    df["category"] = df["category"].str.replace("ALLTYPES_", "", regex=False)
    passing = df[df["n_cells"] >= MIN_CELLS]
    n_animals_passing = passing.groupby("category").size()
    eligible = sorted(n_animals_passing[n_animals_passing >= MIN_ANIMALS].index.tolist())
    return eligible


def load_alltypes_pseudobulk(tissue: str, category: str) -> pd.DataFrame:
    path = IN_DIR / f"celltype_pseudobulk_{tissue}_ALLTYPES_{safe_name(category)}.csv"
    return pd.read_csv(path, index_col=0)


def load_proportions(tissue: str) -> pd.DataFrame:
    """animal_id x category matrix of (cells of that category) / (total
    annotated cells for that animal), computed directly from the per-cell
    metadata export -- every animal included regardless of the eligibility
    rule (a proportion is well-defined even at low counts); the eligibility
    rule only gates which categories enter the family, applied by the caller."""
    md = pd.read_csv(IN_DIR / f"celltype_metadata_{tissue}.csv")
    counts = md.groupby(["animal_id", "CellOntology_Name"]).size().unstack(fill_value=0)
    totals = counts.sum(axis=1)
    return counts.div(totals, axis=0)


def generic_freedman_lane_with_lomo(x_arr: np.ndarray, y_arr: np.ndarray, cov_df: pd.DataFrame, common: list[str]) -> dict:
    """Shared statistical core for all three sub-analyses -- identical
    genuine Freedman-Lane + genuine leave-one-animal-out machinery already
    validated elsewhere in this project (common.freedman_lane,
    genuine_lomo_celltype), with no biology-specific naming baked in."""
    Z_arr = cov_df.values
    fl_result = freedman_lane_exact_unrestricted(y_arr, x_arr, Z_arr)
    lomo = genuine_lomo_celltype(x_arr, y_arr, Z_arr, common)
    x_resid = residualize(pd.Series(x_arr, index=common), cov_df)
    y_resid = residualize(pd.Series(y_arr, index=common), cov_df)
    null_t = fl_result.pop("null_t")
    return {
        **fl_result, "r": fl_result["observed_r"], "n_animals": len(common), "animals": common,
        "leave_one_animal_out": lomo, "x_residual": x_resid.tolist(), "y_residual": y_resid.tolist(),
        "_null_t": null_t,
    }


def holm_within_family(results: dict[str, dict], label: str) -> None:
    testable = {k: v for k, v in results.items() if v and "skipped" not in v}
    if not testable:
        return
    names = list(testable.keys())
    raw_p = [testable[n]["one_sided_p_negative"] for n in names]
    _, adj_p, _, _ = multipletests(raw_p, method="holm")
    for n, p in zip(names, adj_p):
        results[n]["holm_adjusted_p_within_family"] = float(p)
        print(f"  {label}/{n}: Holm-adjusted P (within {len(names)}-test family) = {p:.4f}")


# ---------------------------------------------------------------------------
# Sub-analysis A: liver cell-type localization (predictor = per-liver-cell-
# type Hypoxia score, outcome = fixed whole-tissue WAT NFKB1_RELA score)
# ---------------------------------------------------------------------------
def run_liver_localization(hypoxia_genes: list[str], wat_nfkb_scores: dict[str, pd.Series], manifest: pd.DataFrame) -> dict:
    eligible = determine_eligible_categories("Liver")
    print(f"\n=== Sub-analysis A: Liver cell-type localization ===")
    print(f"Eligible Liver cell types (>= {MIN_CELLS} cells in >= {MIN_ANIMALS}/7 animals): {eligible}")
    all_liver_types_seen = sorted(set(
        pd.read_csv(IN_DIR / "celltype_cell_counts_Liver.csv")["category"]
        .str.replace("ALLTYPES_", "", regex=False)
    ) - {"macrophage_monocyte", "lymphoid"})
    not_eligible = sorted(set(all_liver_types_seen) - set(eligible))
    print(f"NOT eligible (includes hepatic stellate cell if excluded -- see below): {not_eligible}")

    liver_cov = manifest.drop_duplicates("animal_id").set_index("animal_id")

    report = {"eligible_liver_cell_types": eligible, "not_eligible_liver_cell_types": not_eligible}
    for wat_tissue in WAT_TISSUES:
        print(f"\n--- Liver cell types vs. whole-{wat_tissue} NFKB1_RELA ---")
        wat_score = wat_nfkb_scores[wat_tissue]
        results = {}
        for ct in eligible:
            pb = load_alltypes_pseudobulk("Liver", ct)
            hyp_score = score_gene_set_ssgsea(pb, hypoxia_genes, "Hypoxia")
            common = sorted(set(hyp_score.index) & set(wat_score.index))
            if len(common) < 4:
                results[ct] = {"skipped": "fewer than 4 common animals"}
                continue
            cov_df = pd.DataFrame({
                "is_spaceflight": (liver_cov.loc[common, "treatment"] == "spaceflight").astype(float).values,
                "age": liver_cov.loc[common, "age"].astype(float).values,
            }, index=common)
            x_arr, y_arr = hyp_score.loc[common].values, wat_score.loc[common].values
            r = generic_freedman_lane_with_lomo(x_arr, y_arr, cov_df, common)
            null_t = r.pop("_null_t")
            safe = safe_name(ct)
            pd.DataFrame({
                "animal_id": common, "liver_cell_type": ct, "wat_tissue": wat_tissue,
                "liver_celltype_hypoxia_score": x_arr, f"{wat_tissue.lower()}_nfkb1_rela_whole_tissue_score": y_arr,
                "is_spaceflight": cov_df["is_spaceflight"].values, "age": cov_df["age"].values,
                "liver_celltype_hypoxia_residual": r.pop("x_residual"),
                f"{wat_tissue.lower()}_nfkb1_rela_residual": r.pop("y_residual"),
            }).to_csv(OUT_DIR / f"liver_localization_{safe}_vs_{wat_tissue}_per_animal.csv", index=False)
            np.save(OUT_DIR / f"liver_localization_{safe}_vs_{wat_tissue}_permutation_null.npy", null_t)
            results[ct] = r
            print(f"  {ct}: n={r['n_animals']}, r={r['r']:.4f}, one_sided(neg) P={r['one_sided_p_negative']:.4f}, "
                  f"LOMO range {r['leave_one_animal_out']['r_range']}, {r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")
        holm_within_family(results, f"LiverLocalization/{wat_tissue}")
        report[wat_tissue] = results
    return report


# ---------------------------------------------------------------------------
# Sub-analysis B: WAT activation family, expanded to all eligible cell types
# ---------------------------------------------------------------------------
def run_wat_activation_expanded(liver_hypoxia_score: pd.Series, nfkb_genes: list[str], manifest: pd.DataFrame) -> dict:
    print(f"\n=== Sub-analysis B: WAT activation family, expanded to all eligible cell types ===")
    report = {}
    for tissue in WAT_TISSUES:
        eligible = determine_eligible_categories(tissue)
        print(f"\n--- {tissue}: eligible cell types = {eligible} ---")
        long_df = pd.read_csv(IN_DIR / f"celltype_cell_counts_{tissue}.csv")
        long_df = long_df[long_df["category"].str.startswith("ALLTYPES_")].copy()
        long_df["category"] = long_df["category"].str.replace("ALLTYPES_", "", regex=False)
        wide = long_df.pivot(index="animal_id", columns="category", values="n_cells")
        cell_count_rows = [
            {"tissue": tissue, "animal_id": a, **{f"n_{safe_name(c)}_allfam": wide.loc[a, c] for c in eligible}}
            for a in wide.index
        ]

        results = {}
        for ct in eligible:
            counts = load_alltypes_pseudobulk(tissue, ct)
            label = f"{safe_name(ct)}_allfam"
            r = test_one_celltype(tissue, label, counts, liver_hypoxia_score, nfkb_genes, manifest, cell_count_rows)
            results[ct] = r
            if r and "skipped" not in r:
                print(f"  {ct}: n={r['n_animals']}, r={r['r']:.4f}, one_sided(neg) P={r['one_sided_p_negative']:.4f}, "
                      f"LOMO range {r['leave_one_animal_out']['r_range']}, {r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")
            else:
                print(f"  {ct}: {r}")
        holm_within_family(results, f"WATActivationExpanded/{tissue}")
        report[tissue] = results
    return report


# ---------------------------------------------------------------------------
# Sub-analysis C: WAT composition (proportion) family
# ---------------------------------------------------------------------------
def run_wat_composition(liver_hypoxia_score: pd.Series, manifest: pd.DataFrame) -> dict:
    print(f"\n=== Sub-analysis C: WAT composition (cell-type proportion) family ===")
    wat_cov_base = manifest.drop_duplicates("animal_id").set_index("animal_id")
    report = {}
    for tissue in WAT_TISSUES:
        eligible = determine_eligible_categories(tissue)
        print(f"\n--- {tissue}: eligible cell types = {eligible} ---")
        proportions = load_proportions(tissue)

        results = {}
        for ct in eligible:
            if ct not in proportions.columns:
                results[ct] = {"skipped": f"'{ct}' not found in {tissue} per-cell metadata"}
                continue
            prop = proportions[ct]
            common = sorted(set(prop.index) & set(liver_hypoxia_score.index))
            if len(common) < 4:
                results[ct] = {"skipped": "fewer than 4 common animals"}
                continue
            cov_df = pd.DataFrame({
                "is_spaceflight": (wat_cov_base.loc[common, "treatment"] == "spaceflight").astype(float).values,
                "age": wat_cov_base.loc[common, "age"].astype(float).values,
            }, index=common)
            x_arr = liver_hypoxia_score.loc[common].values
            y_arr = prop.loc[common].values
            r = generic_freedman_lane_with_lomo(x_arr, y_arr, cov_df, common)
            null_t = r.pop("_null_t")
            safe = safe_name(ct)
            pd.DataFrame({
                "animal_id": common, "tissue": tissue, "cell_type": ct,
                "liver_hypoxia_score": x_arr, "cell_type_proportion": y_arr,
                "is_spaceflight": cov_df["is_spaceflight"].values, "age": cov_df["age"].values,
                "liver_hypoxia_residual": r.pop("x_residual"), "proportion_residual": r.pop("y_residual"),
            }).to_csv(OUT_DIR / f"wat_composition_{tissue}_{safe}_per_animal.csv", index=False)
            np.save(OUT_DIR / f"wat_composition_{tissue}_{safe}_permutation_null.npy", null_t)
            results[ct] = r
            print(f"  {ct}: n={r['n_animals']}, r={r['r']:.4f}, one_sided(neg) P={r['one_sided_p_negative']:.4f}, "
                  f"LOMO range {r['leave_one_animal_out']['r_range']}, {r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")
        holm_within_family(results, f"WATComposition/{tissue}")
        report[tissue] = results
    return report


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()
    manifest = pd.read_csv(MANIFEST_PATH)

    liver_counts = load_tissue_counts("Liver")
    liver_hypoxia_score = score_gene_set_ssgsea(liver_counts, hypoxia_genes, "Hypoxia")

    wat_nfkb_scores = {}
    for tissue in WAT_TISSUES:
        wat_counts = load_tissue_counts(tissue)
        wat_nfkb_scores[tissue] = score_gene_set_ssgsea(wat_counts, nfkb_genes, "NFKB1_RELA_targets")

    report = {
        "spec": str(SPEC_PATH),
        "reference_whole_tissue_numbers": "SCAT r=-0.392 P=0.304; GAT r=-0.653 P=0.192 (already reported; not re-tested here)",
        "A_liver_celltype_localization": run_liver_localization(hypoxia_genes, wat_nfkb_scores, manifest),
        "B_wat_activation_family_expanded": run_wat_activation_expanded(liver_hypoxia_score, nfkb_genes, manifest),
        "C_wat_composition_family": run_wat_composition(liver_hypoxia_score, manifest),
    }

    out_path = OUT_DIR / "composition_activation_report.json"
    out_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {out_path}")
    return report


if __name__ == "__main__":
    main()
