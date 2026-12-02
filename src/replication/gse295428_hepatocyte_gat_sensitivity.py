"""LOCKED, EXPLORATORY -- per config/gse295428_composition_activation_amendment1_hepatocyte_sensitivity.json.
Stress-tests the single strongest result in this investigation thread
(Liver hepatocyte Hypoxia score vs. whole-GAT NFKB1_RELA score, r=-0.9927,
one-sided P=0.0028, Holm-adjusted P=0.0167 within its 6-cell-type family)
against two independent concerns: (1) per-animal cell-count/UMI-depth
differences (hepatocyte 86-885 cells, GAT 261-774 cells) driving the
correlation rather than biology; (2) dependence on the specific ssGSEA
implementation.

Reuses this project's own already-validated rarefaction primitives
UNCHANGED: build_downsampled_pseudobulk_iteration (genuine cell-level
subsampling) and rarefy_pseudobulk (true multivariate-hypergeometric UMI
rarefaction, not multinomial) -- the same combination already used once
before for the BAT robustness battery, just with fresh per-tissue targets
computed from this analysis's own data rather than reusing BAT's numbers.

Do NOT add this analysis, or any number from it, to any manuscript file.

Run directly (after src/r/extract_raw_cells.R has produced
rawcells_Liver_hepatocyte_{matrix.mtx,genes.txt,cells.csv} and
rawcells_GAT_ALL_{matrix.mtx,genes.txt,cells.csv}):
    python src/replication/gse295428_hepatocyte_gat_sensitivity.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse
import scipy.stats
from scipy.io import mmread

from common.freedman_lane import freedman_lane_exact_unrestricted
from replication.gse295428_liver_wat_crossmission_test import load_covariates, load_gene_lists, score_gene_set_ssgsea
from replication.gse295428_replication import build_downsampled_pseudobulk_iteration, median_of_ratios_normalize
from replication.gse295428_specificity_gate import rarefy_pseudobulk

IN_DIR = Path("results/gse295428_replication/real_annotation_celltype")
OUT_DIR = Path("results/gse295428_replication/real_annotation_celltype")
MANIFEST_PATH = Path("results/gse295428_replication/sample_manifest.csv")
N_SEEDS = 300


def load_raw_cells(prefix: str) -> tuple[scipy.sparse.csr_matrix, np.ndarray, pd.DataFrame]:
    mat = mmread(IN_DIR / f"{prefix}_matrix.mtx").tocsr()  # genes x cells, as written by R
    genes = np.array([g.strip() for g in (IN_DIR / f"{prefix}_genes.txt").read_text().splitlines()])
    cells = pd.read_csv(IN_DIR / f"{prefix}_cells.csv")
    return mat.T.tocsr(), genes, cells  # transpose to cells x genes for AnnData


def build_animal_adata_dict(mat_cells_x_genes: scipy.sparse.csr_matrix, genes: np.ndarray, cells: pd.DataFrame) -> dict[str, ad.AnnData]:
    out = {}
    for animal_id, sub in cells.groupby("animal_id"):
        idx = sub.index.values
        out[animal_id] = ad.AnnData(X=mat_cells_x_genes[idx], var=pd.DataFrame(index=genes))
    return out


def score_rank_based(pb: pd.DataFrame, gene_list: list[str]) -> pd.Series:
    """Mean percentile rank (within each animal's full detected-gene ranking)
    of the frozen gene list -- a simple, assumption-light alternative to
    ssGSEA's running-sum enrichment statistic."""
    expr = median_of_ratios_normalize(pb)
    expr.index = expr.index.str.upper()
    present = [g for g in set(x.upper() for x in gene_list) if g in expr.index]
    ranks = expr.rank(axis=0, pct=True)
    return ranks.loc[present].mean(axis=0)


def score_mean_z(pb: pd.DataFrame, gene_list: list[str]) -> pd.Series:
    """Mean of per-gene z-scores (across animals) for the frozen gene list --
    a linear, non-rank alternative to ssGSEA."""
    expr = median_of_ratios_normalize(pb)
    expr.index = expr.index.str.upper()
    present = [g for g in set(x.upper() for x in gene_list) if g in expr.index]
    z = expr.loc[present].sub(expr.loc[present].mean(axis=1), axis=0).div(expr.loc[present].std(axis=1, ddof=1), axis=0)
    return z.mean(axis=0)


def run_freedman_lane(x: pd.Series, y: pd.Series, cov_df: pd.DataFrame, common: list[str]) -> tuple[float, float]:
    x_arr, y_arr = x.loc[common].values, y.loc[common].values
    r = freedman_lane_exact_unrestricted(y_arr, x_arr, cov_df.values)
    return r["observed_r"], r["one_sided_p_negative"]


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()
    manifest = pd.read_csv(MANIFEST_PATH)

    print("=== Loading raw per-cell matrices ===")
    hep_mat, hep_genes, hep_cells = load_raw_cells("rawcells_Liver_hepatocyte")
    gat_mat, gat_genes, gat_cells = load_raw_cells("rawcells_GAT_ALL")
    hep_adata = build_animal_adata_dict(hep_mat, hep_genes, hep_cells)
    gat_adata = build_animal_adata_dict(gat_mat, gat_genes, gat_cells)

    common_animals = sorted(set(hep_adata) & set(gat_adata))
    print(f"Common animals (n={len(common_animals)}): {common_animals}")
    hep_adata = {a: hep_adata[a] for a in common_animals}
    gat_adata = {a: gat_adata[a] for a in common_animals}

    target_n_hep = min(a.n_obs for a in hep_adata.values())
    target_n_gat = min(a.n_obs for a in gat_adata.values())
    print(f"target_n_cells: hepatocyte={target_n_hep}, GAT={target_n_gat}")

    # Empirical safe UMI target: mean UMI/cell x target_n_cells, min across
    # animals, then a 20% safety margin so no seed's stochastic draw falls
    # short (which would raise AssertionError inside rarefy_pseudobulk).
    hep_umi_per_cell = {a: float(v.X.sum()) / v.n_obs for a, v in hep_adata.items()}
    gat_umi_per_cell = {a: float(v.X.sum()) / v.n_obs for a, v in gat_adata.items()}
    target_umi_hep = int(0.65 * min(hep_umi_per_cell.values()) * target_n_hep)
    target_umi_gat = int(0.65 * min(gat_umi_per_cell.values()) * target_n_gat)
    print(f"target_total_umi: hepatocyte={target_umi_hep}, GAT={target_umi_gat}")

    cov = manifest.drop_duplicates("animal_id").set_index("animal_id")
    cov_df = pd.DataFrame({
        "is_spaceflight": (cov.loc[common_animals, "treatment"] == "spaceflight").astype(float).values,
        "age": cov.loc[common_animals, "age"].astype(float).values,
    }, index=common_animals)

    # --- Sensitivity check 1: equal-cell + equal-UMI rarefaction, N_SEEDS ---
    # A given seed's random cell subsample can occasionally fall short of
    # target_total_umi purely by chance (per-cell UMI depth varies within an
    # animal, not just between animals) -- skipped and counted rather than
    # crashing the whole battery, standard practice in rarefaction workflows.
    # The margin below was set to keep this rare, not to eliminate it outright.
    print(f"\n=== Rarefaction battery ({N_SEEDS} seeds) ===")
    rows = []
    n_skipped = 0
    for seed in range(N_SEEDS):
        hep_pb = build_downsampled_pseudobulk_iteration(hep_adata, target_n_hep, seed)
        gat_pb = build_downsampled_pseudobulk_iteration(gat_adata, target_n_gat, seed)
        try:
            hep_pb_raref = rarefy_pseudobulk(hep_pb, target_umi_hep, np.random.default_rng(seed + 10_000_000))
            gat_pb_raref = rarefy_pseudobulk(gat_pb, target_umi_gat, np.random.default_rng(seed + 20_000_000))
        except AssertionError as e:
            n_skipped += 1
            print(f"  seed {seed}: SKIPPED ({e})")
            continue

        hyp_score = score_gene_set_ssgsea(hep_pb_raref, hypoxia_genes, "Hypoxia")
        nfkb_score = score_gene_set_ssgsea(gat_pb_raref, nfkb_genes, "NFKB1_RELA_targets")
        common = sorted(set(hyp_score.index) & set(nfkb_score.index) & set(common_animals))
        r, p = run_freedman_lane(hyp_score, nfkb_score, cov_df.loc[common], common)
        rows.append({"seed": seed, "r": r, "one_sided_p_negative": p})
        if seed % 50 == 0:
            print(f"  seed {seed}: r={r:.4f}, p={p:.4f}")

    raref_df = pd.DataFrame(rows)
    raref_df.to_csv(OUT_DIR / "hepatocyte_gat_rarefaction_seeds.csv", index=False)
    median_r = float(raref_df["r"].median())
    frac_neg = float((raref_df["r"] < 0).mean())
    frac_sig = float((raref_df["one_sided_p_negative"] <= 0.05).mean())
    r_iqr = [float(raref_df["r"].quantile(0.25)), float(raref_df["r"].quantile(0.75))]
    p_iqr = [float(raref_df["one_sided_p_negative"].quantile(0.25)), float(raref_df["one_sided_p_negative"].quantile(0.75))]
    print(f"\nRarefaction summary ({len(raref_df)} of {N_SEEDS} seeds succeeded, {n_skipped} skipped for insufficient UMI depth): "
          f"median r={median_r:.4f} (IQR [{r_iqr[0]:.4f}, {r_iqr[1]:.4f}]), {frac_neg:.1%} negative sign, "
          f"{frac_sig:.1%} one-sided P<=0.05 (P IQR [{p_iqr[0]:.4f}, {p_iqr[1]:.4f}])")

    # --- Sensitivity check 2: alternative scoring on the ORIGINAL (non-rarefied) pseudobulk ---
    print("\n=== Alternative scoring methods (original, non-rarefied pseudobulk) ===")
    from replication.gse295428_liver_wat_crossmission_test import load_tissue_counts
    liver_hep_pb_full = pd.DataFrame({a: np.asarray(v.X.sum(axis=0)).flatten() for a, v in hep_adata.items()}, index=hep_genes)
    gat_pb_full = pd.DataFrame({a: np.asarray(v.X.sum(axis=0)).flatten() for a, v in gat_adata.items()}, index=gat_genes)

    original_ssgsea = {
        "hep": score_gene_set_ssgsea(liver_hep_pb_full, hypoxia_genes, "Hypoxia"),
        "gat": score_gene_set_ssgsea(gat_pb_full, nfkb_genes, "NFKB1_RELA_targets"),
    }
    rank_based = {
        "hep": score_rank_based(liver_hep_pb_full, hypoxia_genes),
        "gat": score_rank_based(gat_pb_full, nfkb_genes),
    }
    mean_z = {
        "hep": score_mean_z(liver_hep_pb_full, hypoxia_genes),
        "gat": score_mean_z(gat_pb_full, nfkb_genes),
    }

    scoring_results = {}
    for name, scores in [("ssGSEA (original)", original_ssgsea), ("rank_based", rank_based), ("mean_z", mean_z)]:
        common = sorted(set(scores["hep"].index) & set(scores["gat"].index) & set(common_animals))
        r, p = run_freedman_lane(scores["hep"], scores["gat"], cov_df.loc[common], common)
        scoring_results[name] = {"r": r, "one_sided_p_negative": p, "n": len(common)}
        print(f"  {name}: n={len(common)}, r={r:.4f}, one-sided P={p:.4f}")

    report = {
        "amendment": "config/gse295428_composition_activation_amendment1_hepatocyte_sensitivity.json",
        "target_n_cells": {"hepatocyte": target_n_hep, "GAT": target_n_gat},
        "target_total_umi": {"hepatocyte": target_umi_hep, "GAT": target_umi_gat},
        "n_seeds": N_SEEDS,
        "rarefaction_summary": {"n_seeds_succeeded": len(raref_df), "n_seeds_skipped": n_skipped,
                                 "median_r": median_r, "r_iqr": r_iqr,
                                 "fraction_negative_sign": frac_neg, "fraction_p_le_0.05": frac_sig,
                                 "one_sided_p_iqr": p_iqr},
        "scoring_method_comparison": scoring_results,
        "multiplicity_views": {
            "within_GAT_family_holm": 0.0167,
            "combined_12_test_SCAT_GAT_holm": 0.0333,
            "all_42_test_holm": 0.1167,
        },
    }
    out_path = OUT_DIR / "hepatocyte_gat_sensitivity_report.json"
    out_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {out_path}")
    return report


if __name__ == "__main__":
    main()
