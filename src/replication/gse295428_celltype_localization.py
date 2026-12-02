"""LOCKED, EXPLORATORY -- WAT cell-type localization of the Liver-
Hypoxia/WAT-NFKB1-RELA association, per
config/gse295428_celltype_localization_spec.json, frozen before any
cell was classified or any cell-type pseudobulk score was computed.

SCAT is primary (3 cell-type tests, Holm-corrected as its own family);
GAT is secondary (repeated because it gave the largest tissue-level
association, its own separate Holm-corrected 3-test family). Marker-
based cell classification (not clustering) to avoid post-hoc cluster-
identity researcher degrees of freedom. All 3 cell types are always
reported for both tissues -- no cherry-picking by smallest P.

Do NOT add this analysis, or any number from it, to any manuscript
file.

Run directly:
    python src/replication/gse295428_celltype_localization.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

from common.freedman_lane import freedman_lane_exact_unrestricted
from replication.gse295428_liver_wat_crossmission_test import (
    load_covariates,
    load_gene_lists,
    load_technical_ncells,
    score_gene_set_ssgsea,
)
from replication.gse295428_replication import PRIMARY_QC_VARIANT, QC_VARIANTS, RAW_DIR, load_sample_matrix, median_of_ratios_normalize

OUT_DIR = Path("results/gse295428_replication")
SPEC_PATH = Path("config/gse295428_celltype_localization_spec.json")

MIN_CELLS_PER_ANIMAL = 10
CELL_TYPE_PANELS = {
    "adipocyte": ["ADIPOQ", "PLIN1", "FABP4", "LEP", "CFD"],
    "macrophage_monocyte": ["ADGRE1", "CD68", "LYZ2", "ITGAM", "CSF1R"],
    "lymphoid": ["CD3E", "CD3D", "CD3G", "CD19", "NKG7", "KLRB1C"],
}


def qc_pass_mask(adata) -> np.ndarray:
    import scanpy as sc

    adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
    p = QC_VARIANTS[PRIMARY_QC_VARIANT]
    return (
        (adata.obs["n_genes_by_counts"] >= p["min_genes"])
        & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
        & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
    ).values


def classify_cells(adata) -> pd.Series:
    import scanpy as sc

    norm = adata.copy()
    sc.pp.normalize_total(norm)
    sc.pp.log1p(norm)
    norm.var_names = norm.var_names.str.upper()
    norm.var_names_make_unique()

    panel_scores = {}
    for name, markers in CELL_TYPE_PANELS.items():
        present = [g for g in markers if g in norm.var_names]
        if not present:
            panel_scores[name] = np.zeros(norm.n_obs)
            continue
        sub = norm[:, present].X
        sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        panel_scores[name] = sub.mean(axis=1)

    score_df = pd.DataFrame(panel_scores, index=adata.obs_names)
    best = score_df.idxmax(axis=1)
    best_score = score_df.max(axis=1)
    best[best_score <= 0] = "unclassified"
    return best


def load_sample_for_animal(tissue: str, animal_id: str, manifest: pd.DataFrame):
    row = manifest[(manifest["tissue"] == tissue) & (manifest["animal_id"] == animal_id)].iloc[0]
    return load_sample_matrix(RAW_DIR / tissue, row["gsm"])


def build_celltype_pseudobulk(tissue: str, animals: list[str], manifest: pd.DataFrame) -> tuple[dict[str, pd.DataFrame], list[dict]]:
    """Returns ({cell_type: DataFrame(genes x animals)}, cell_count_rows) --
    one column per animal that has >= MIN_CELLS_PER_ANIMAL QC-passing,
    classified cells of that type."""
    per_type_cols = {name: {} for name in CELL_TYPE_PANELS}
    n_cells_report = []

    for animal_id in animals:
        adata = load_sample_for_animal(tissue, animal_id, manifest)
        mask = qc_pass_mask(adata)
        adata_qc = adata[mask].copy()
        labels = classify_cells(adata_qc)

        row = {"tissue": tissue, "animal_id": animal_id, "n_qc_pass": int(mask.sum())}
        for name in CELL_TYPE_PANELS:
            cell_mask = (labels == name).values
            n_cells = int(cell_mask.sum())
            row[f"n_{name}"] = n_cells
            if n_cells >= MIN_CELLS_PER_ANIMAL:
                summed = np.asarray(adata_qc[cell_mask].X.sum(axis=0)).flatten()
                per_type_cols[name][animal_id] = pd.Series(summed, index=adata_qc.var_names)
        row["n_unclassified"] = int((labels == "unclassified").sum())
        n_cells_report.append(row)
        print(f"  {tissue} {animal_id}: {row}")

    pd.DataFrame(n_cells_report).to_csv(OUT_DIR / f"celltype_localization_{tissue}_cell_counts.csv", index=False)
    return {name: pd.DataFrame(cols) for name, cols in per_type_cols.items()}, n_cells_report


def residualize(y: pd.Series, X_df: pd.DataFrame) -> np.ndarray:
    X = sm.add_constant(X_df, has_constant="add")
    return sm.OLS(y.values, X).fit().resid.values


def genuine_lomo_celltype(x: np.ndarray, y: np.ndarray, Z: np.ndarray, animals: list[str]) -> dict:
    """Real leave-one-animal-out: refits both x~Z and y~Z on the remaining
    animals for each exclusion (Z here has no PCA step to rebuild, unlike
    the tissue-level test, but the covariate regressions are still refit
    fresh each time rather than reusing full-sample residuals)."""
    n = len(x)
    rows = []
    for i, held_out in enumerate(animals):
        keep = [j for j in range(n) if j != i]
        x_resid_k = residualize(pd.Series(x[keep]), pd.DataFrame(Z[keep]))
        y_resid_k = residualize(pd.Series(y[keep]), pd.DataFrame(Z[keep]))
        rows.append({"held_out_animal": held_out, "r": float(np.corrcoef(x_resid_k, y_resid_k)[0, 1])})
    df = pd.DataFrame(rows)
    full_r = float(np.corrcoef(residualize(pd.Series(x), pd.DataFrame(Z)), residualize(pd.Series(y), pd.DataFrame(Z)))[0, 1])
    return {
        "per_animal": df.to_dict(orient="records"),
        "r_range": [float(df["r"].min()), float(df["r"].max())],
        "fraction_same_sign_as_full": float(np.mean(np.sign(df["r"]) == np.sign(full_r))),
    }


def test_one_celltype(tissue: str, cell_type: str, celltype_counts: pd.DataFrame, liver_hypoxia_score: pd.Series,
                       nfkb_genes: list[str], manifest: pd.DataFrame, cell_count_rows: list[dict]) -> dict | None:
    animals = list(celltype_counts.columns)
    if len(animals) < 4:
        return {"cell_type": cell_type, "n_animals": len(animals), "skipped": "fewer than 4 animals meet the minimum-cell threshold"}

    expr = median_of_ratios_normalize(celltype_counts)
    expr.index = expr.index.str.upper()
    score = score_gene_set_ssgsea(celltype_counts, nfkb_genes, "NFKB1_RELA_targets")

    common = sorted(set(animals) & set(liver_hypoxia_score.index) & set(score.index))
    cov = manifest.drop_duplicates("animal_id").set_index("animal_id").loc[common, ["treatment", "age"]]
    cov_df = pd.DataFrame({
        "is_spaceflight": (cov["treatment"] == "spaceflight").astype(float).values,
        "age": cov["age"].astype(float).values,
    }, index=common)

    x_arr = liver_hypoxia_score.loc[common].values
    y_arr = score.loc[common].values
    Z_arr = cov_df.values

    fl_result = freedman_lane_exact_unrestricted(y_arr, x_arr, Z_arr)
    lomo = genuine_lomo_celltype(x_arr, y_arr, Z_arr, common)

    # Full-sample residuals for export/inspection (matching the tissue-level export's
    # convention) -- the inferential P value above comes from the genuine Freedman-Lane
    # reconstruction/refit, not from these residuals directly.
    liver_resid = residualize(pd.Series(x_arr, index=common), cov_df)
    nfkb_resid = residualize(pd.Series(y_arr, index=common), cov_df)

    umi_counts = celltype_counts[common].sum(axis=0)
    n_cells_by_animal = {row["animal_id"]: row[f"n_{cell_type}"] for row in cell_count_rows if row["tissue"] == tissue}
    per_animal_table = pd.DataFrame({
        "animal_id": common,
        "tissue": tissue, "cell_type": cell_type,
        "n_cells": [n_cells_by_animal.get(a) for a in common],
        "total_umis": [float(umi_counts[a]) for a in common],
        "liver_hypoxia_score": x_arr,
        "nfkb1_rela_score": y_arr,
        "is_spaceflight": cov_df["is_spaceflight"].values,
        "age": cov_df["age"].values,
        "liver_hypoxia_residual": liver_resid,
        "nfkb1_rela_residual": nfkb_resid,
    })
    per_animal_table.to_csv(OUT_DIR / f"celltype_localization_{tissue}_{cell_type}_per_animal.csv", index=False)
    null_t = fl_result.pop("null_t")
    np.save(OUT_DIR / f"celltype_localization_{tissue}_{cell_type}_permutation_null.npy", null_t)

    result = {**fl_result, "r": fl_result["observed_r"], "cell_type": cell_type, "n_animals": len(common),
              "animals": common, "leave_one_animal_out": lomo}
    return result


def run_tissue(tissue: str, liver_hypoxia_score: pd.Series, nfkb_genes: list[str], animals: list[str], manifest: pd.DataFrame) -> dict:
    print(f"\n=== {tissue}: building per-cell-type pseudobulk ===")
    celltype_pb, cell_count_rows = build_celltype_pseudobulk(tissue, animals, manifest)

    results = {}
    for cell_type, counts in celltype_pb.items():
        print(f"\n--- {tissue} / {cell_type} ---")
        r = test_one_celltype(tissue, cell_type, counts, liver_hypoxia_score, nfkb_genes, manifest, cell_count_rows)
        results[cell_type] = r
        if r and "skipped" not in r:
            print(f"  n={r['n_animals']}, r={r['r']:.4f}, GENUINE Freedman-Lane one-sided(neg) P={r['one_sided_p_negative']:.4f}, "
                  f"two-sided P={r['two_sided_p']:.4f}, LOMO r range {r['leave_one_animal_out']['r_range']}, "
                  f"{r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")
        else:
            print(f"  {r}")

    testable = {k: v for k, v in results.items() if v and "skipped" not in v}
    if testable:
        names = list(testable.keys())
        raw_p = [testable[n]["one_sided_p_negative"] for n in names]
        _, adj_p, _, _ = multipletests(raw_p, method="holm")
        for n, p in zip(names, adj_p):
            results[n]["holm_adjusted_p_within_tissue_family"] = float(p)
            print(f"  {tissue}/{n}: Holm-adjusted P (within {tissue}'s 3-cell-type family) = {p:.4f}")

    return results


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()
    from replication.gse295428_liver_wat_crossmission_test import load_tissue_counts

    liver_counts = load_tissue_counts("Liver")
    liver_hypoxia_score = score_gene_set_ssgsea(liver_counts, hypoxia_genes, "Hypoxia")
    animals = sorted(liver_hypoxia_score.index)
    print(f"Animals (Liver-side, n={len(animals)}): {animals}")

    manifest = pd.read_csv(Path("results/gse295428_replication/sample_manifest.csv"))

    report = {"spec": str(SPEC_PATH), "primary_tissue": "SCAT", "secondary_tissue": "GAT"}
    report["SCAT"] = run_tissue("SCAT", liver_hypoxia_score, nfkb_genes, animals, manifest)
    report["GAT"] = run_tissue("GAT", liver_hypoxia_score, nfkb_genes, animals, manifest)

    (OUT_DIR / "celltype_localization_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {OUT_DIR / 'celltype_localization_report.json'}")
    return report


if __name__ == "__main__":
    main()
