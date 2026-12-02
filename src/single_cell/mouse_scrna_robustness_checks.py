"""Single-cell robustness checks requested on top of the existing mouse
bone marrow atlas (mouse_scrna_atlas.py) and factor-module scoring
(mouse_scrna_factor_modules.py): age stratification, doublet detection,
sample/batch-mixing diagnostics, reference-based annotation validation,
and mouse-level compositional testing.

RRRM-2 includes both young (YNG) and old (OLD) mice (balanced 4/4 by
flight status within each age group); the existing factor-module
flight-vs-ground test did not stratify by or model age.

Run directly:
    python src/single_cell/mouse_scrna_robustness_checks.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import statsmodels.formula.api as smf

ATLAS_PATH = Path("results/mouse_scrna/mouse_scrna_processed_atlas.h5ad")
MODULES_PATH = Path("results/mouse_scrna/mouse_scrna_cell_annotations_with_modules.csv")
OUT_DIR = Path("results/mouse_scrna")
N_PERM = 2000
SEED = 0


# =====================================================================
# 1. Doublet detection (per-sample, scanpy's scrublet reimplementation)
# =====================================================================
def run_doublet_detection() -> pd.DataFrame:
    print("=== Doublet detection (per-sample scrublet) ===")
    atlas = ad.read_h5ad(ATLAS_PATH)
    atlas.X = atlas.layers["counts"].copy()  # scrublet needs raw counts

    rows = []
    for sample in atlas.obs["sample"].unique():
        sub = atlas[atlas.obs["sample"] == sample].copy()
        try:
            sc.pp.scrublet(sub, random_state=SEED, verbose=False)
        except Exception as e:
            print(f"  {sample}: scrublet failed ({e}), skipping")
            continue
        n_doublet = int(sub.obs["predicted_doublet"].sum())
        rows.append({
            "sample": sample, "n_cells": sub.n_obs, "n_predicted_doublets": n_doublet,
            "pct_doublets": 100 * n_doublet / sub.n_obs,
            "doublet_score_mean": float(sub.obs["doublet_score"].mean()),
        })
        atlas.obs.loc[sub.obs_names, "doublet_score"] = sub.obs["doublet_score"].values
        atlas.obs.loc[sub.obs_names, "predicted_doublet"] = sub.obs["predicted_doublet"].values
        print(f"  {sample}: {n_doublet}/{sub.n_obs} predicted doublets ({100 * n_doublet / sub.n_obs:.1f}%)")

    report = pd.DataFrame(rows)
    report.to_csv(OUT_DIR / "robustness_doublet_summary.csv", index=False)
    atlas.obs[["sample", "mouse_id", "tissue", "flight", "age_group", "leiden",
               "doublet_score", "predicted_doublet"]].to_csv(OUT_DIR / "robustness_doublet_per_cell.csv")
    print(f"\nOverall: {report['n_predicted_doublets'].sum()} / {report['n_cells'].sum()} cells "
          f"predicted doublets ({100 * report['n_predicted_doublets'].sum() / report['n_cells'].sum():.2f}%)")
    return report


# =====================================================================
# 2. Sample/batch-mixing diagnostic
# =====================================================================
def batch_mixing_diagnostic() -> pd.DataFrame:
    print("\n=== Sample-mixing diagnostic (per Leiden cluster) ===")
    atlas = ad.read_h5ad(ATLAS_PATH)
    obs = atlas.obs

    rows = []
    for cluster in sorted(obs["leiden"].unique(), key=int):
        sub = obs[obs["leiden"] == cluster]
        sample_counts = sub["sample"].value_counts(normalize=True)
        n_samples_present = (sub["sample"].value_counts() > 0).sum()
        entropy = -(sample_counts * np.log(sample_counts + 1e-12)).sum()
        max_entropy = np.log(obs["sample"].nunique())
        rows.append({
            "leiden_cluster": cluster, "n_cells": len(sub),
            "n_samples_present_of_32": n_samples_present,
            "sample_entropy": entropy, "max_possible_entropy": max_entropy,
            "normalized_entropy": entropy / max_entropy,
            "top_sample_fraction": sample_counts.max(),
        })
    report = pd.DataFrame(rows)
    report.to_csv(OUT_DIR / "robustness_batch_mixing_by_cluster.csv", index=False)
    print(report.to_string(index=False))
    print(f"\nMean normalized sample-mixing entropy across clusters: {report['normalized_entropy'].mean():.3f} "
          f"(1.0 = perfectly even sample mixing, low values indicate one/few samples dominate a cluster)")
    return report


# =====================================================================
# 3. Reference-based annotation validation (celltypist, cross-species)
# =====================================================================
def celltypist_validation() -> pd.DataFrame:
    print("\n=== Reference-based annotation validation (celltypist, Immune_All_Low.pkl) ===")
    print("Caveat: this model is trained on human tissue; applied here by gene-symbol "
          "matching (celltypist upper-cases and intersects gene symbols) as a cross-species "
          "concordance check, not a validated mouse reference -- no mouse bone-marrow-specific "
          "celltypist model exists.")
    import celltypist
    from celltypist import models

    models.download_models(model="Immune_All_Low.pkl", force_update=False)
    model = models.Model.load(model="Immune_All_Low.pkl")

    atlas = ad.read_h5ad(ATLAS_PATH)
    adata = atlas.copy()
    adata.var_names = adata.var_names.str.upper()
    adata.var_names_make_unique()
    # celltypist expects log1p-normalized-to-10000 data in .X; atlas.X is already
    # log1p-normalized (scanpy standard pipeline) but confirm scale matches training
    predictions = celltypist.annotate(adata, model=model, majority_voting=True)
    result = predictions.to_adata()

    out = atlas.obs[["sample", "mouse_id", "tissue", "flight", "age_group", "leiden"]].copy()
    out["cell_type_marker_based"] = pd.read_csv(MODULES_PATH, index_col=0).loc[out.index, "cell_type"]
    out["celltypist_label"] = result.obs["majority_voting"].values
    out.to_csv(OUT_DIR / "robustness_celltypist_comparison.csv")

    crosstab = pd.crosstab(out["cell_type_marker_based"], out["celltypist_label"])
    crosstab.to_csv(OUT_DIR / "robustness_celltypist_crosstab.csv")
    print(crosstab.to_string())

    # simple concordance metric: for each marker-based label, what fraction of cells
    # got a celltypist label containing a biologically matching keyword?
    keyword_map = {
        "HSC_Progenitor": ["HSC", "progenitor", "stem"],
        "Erythroid": ["Erythro"],
        "Megakaryocyte": ["Megakaryo"],
        "Neutrophil_Granulocyte": ["Neutrophil", "Granulocyte"],
        "Monocyte_Macrophage": ["Monocyte", "Macrophage"],
        "Dendritic_Cell": ["Dendritic", "DC"],
        "B_Cell": ["B cell", "Plasma"],
        "T_Cell": ["T cell", "ILC"],
        "NK_Cell": ["NK"],
        "Stromal_Osteolineage": ["Stromal", "Fibroblast", "Endothel"],
    }
    rows = []
    for marker_label, keywords in keyword_map.items():
        sub = out[out["cell_type_marker_based"] == marker_label]
        if len(sub) == 0:
            continue
        matches = sub["celltypist_label"].str.contains("|".join(keywords), case=False, na=False)
        rows.append({"marker_based_label": marker_label, "n_cells": len(sub),
                      "pct_celltypist_concordant": 100 * matches.mean()})
    concordance = pd.DataFrame(rows)
    concordance.to_csv(OUT_DIR / "robustness_celltypist_concordance_summary.csv", index=False)
    print("\nConcordance summary (marker-based label vs. keyword-matched celltypist call):")
    print(concordance.to_string(index=False))
    return concordance


# =====================================================================
# 4. Age-stratified / flight x age mouse-level model
# =====================================================================
def age_stratified_model() -> pd.DataFrame:
    print("\n=== Flight x age mouse-level model (per module, per cell type) ===")
    obs = pd.read_csv(MODULES_PATH, index_col=0)

    rows = []
    for module in ["Factor1_module", "Factor2_module"]:
        for cell_type in obs["cell_type"].unique():
            sub = obs[obs["cell_type"] == cell_type]
            wide = sub.pivot_table(index="mouse_id", columns="tissue", values=module)
            labels = sub.drop_duplicates("mouse_id").set_index("mouse_id")[["flight", "age_group"]]
            mouse_mean = wide.mean(axis=1)
            df = pd.concat([mouse_mean.rename("score"), labels], axis=1).dropna()
            if df["flight"].nunique() < 2 or df["age_group"].nunique() < 2 or len(df) < 8:
                continue
            df["flight_bin"] = df["flight"].str.contains("Flight", case=False).astype(int)
            df["age_bin"] = (df["age_group"] == "OLD").astype(int)

            model = smf.ols("score ~ flight_bin * age_bin", data=df).fit()
            rows.append({
                "module": module, "cell_type": cell_type, "n_mice": len(df),
                "flight_coef": model.params.get("flight_bin", np.nan),
                "flight_p": model.pvalues.get("flight_bin", np.nan),
                "age_coef": model.params.get("age_bin", np.nan),
                "age_p": model.pvalues.get("age_bin", np.nan),
                "flight_x_age_coef": model.params.get("flight_bin:age_bin", np.nan),
                "flight_x_age_p": model.pvalues.get("flight_bin:age_bin", np.nan),
            })
    report = pd.DataFrame(rows)

    from statsmodels.stats.multitest import multipletests
    for col_p, col_q in [("flight_p", "flight_q"), ("age_p", "age_q"), ("flight_x_age_p", "flight_x_age_q")]:
        mask = report[col_p].notna()
        q = np.full(len(report), np.nan)
        if mask.sum() > 0:
            _, q[mask.values], _, _ = multipletests(report.loc[mask, col_p], method="fdr_bh")
        report[col_q] = q

    report.to_csv(OUT_DIR / "robustness_flight_x_age_model.csv", index=False)
    print(report.to_string(index=False))
    n_sig_flight = (report["flight_q"] < 0.05).sum()
    n_sig_interaction = (report["flight_x_age_q"] < 0.05).sum()
    print(f"\n{n_sig_flight} of {len(report)} tests show BH-significant flight effect; "
          f"{n_sig_interaction} show BH-significant flight x age interaction.")
    return report


# =====================================================================
# 5. Mouse-level compositional test (cell-type proportions)
# =====================================================================
def compositional_test() -> pd.DataFrame:
    print("\n=== Mouse-level compositional test (cell-type proportions) ===")
    obs = pd.read_csv(MODULES_PATH, index_col=0)
    counts = obs.groupby(["mouse_id", "cell_type"]).size().unstack(fill_value=0)
    props = counts.div(counts.sum(axis=1), axis=0)
    labels = obs.drop_duplicates("mouse_id").set_index("mouse_id")[["flight", "age_group"]]
    props = props.join(labels)

    rng = np.random.default_rng(SEED)
    rows = []
    for cell_type in counts.columns:
        y = props[cell_type].values
        flight = props["flight"].str.contains("Flight", case=False).values
        observed = y[flight].mean() - y[~flight].mean()
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            perm_flight = rng.permutation(flight)
            null[i] = y[perm_flight].mean() - y[~perm_flight].mean()
        b = int(np.sum(np.abs(null) >= abs(observed)))
        p = (b + 1) / (N_PERM + 1)
        rows.append({"cell_type": cell_type, "flight_minus_ground_proportion_diff": observed, "permutation_p": p})

    report = pd.DataFrame(rows).sort_values("permutation_p")
    from statsmodels.stats.multitest import multipletests
    _, q, _, _ = multipletests(report["permutation_p"], method="fdr_bh")
    report["q_BH"] = q
    report.to_csv(OUT_DIR / "robustness_compositional_test.csv", index=False)
    print(report.to_string(index=False))
    return report


def main():
    doublets = run_doublet_detection()
    mixing = batch_mixing_diagnostic()
    try:
        concordance = celltypist_validation()
    except Exception as e:
        print(f"\ncelltypist validation failed: {e}")
        concordance = None
    age_model = age_stratified_model()
    composition = compositional_test()
    return doublets, mixing, concordance, age_model, composition


if __name__ == "__main__":
    main()
