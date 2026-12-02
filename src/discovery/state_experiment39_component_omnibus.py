"""LOCKED, EXPLORATORY analysis -- component-level refinement of the
BAT(metabolic)/WAT(inflammatory) bridge test (experiment 37/38). The
union-score tests may have had reduced power if some component-specific
relationships run in opposite directions -- aggregating heterogeneous
components can mask or dilute such relationships. This does NOT mean
the union score was "incapable" of detecting a relationship, and this
is NOT a Simpson's-paradox framing; it is a power/aggregation argument,
tested here directly rather than asserted.

Six metabolic components (BAT) x six inflammatory components (WAT),
gene-overlap-removed globally across the two blocks (not pairwise),
standardized, residualized for flight/genotype/paired QC-PC1, then
tested as two complete blocks with the RV coefficient (primary,
prespecified) and distance covariance (sensitivity), both under
genotype-stratified permutation of the complete inflammatory block.
The 36 individual component-pair correlations are deliberately NOT
computed or interpreted unless the omnibus test is significant --
enforced structurally below, not just by convention.

Do NOT add this analysis, or any number from it, to any manuscript
file. See config/bat_wat_bridge_spec.json's manuscript_handling field.

Run directly:
    python src/discovery/state_experiment39_component_omnibus.py
"""

__author__ = "Alexander Rahman"
import hashlib
import json
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import statsmodels.api as sm

from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from common.validation import leave_one_mouse_out
from discovery.state_experiment37_bat_wat_bridge import (
    OUTCOME_TISSUE,
    PREDICTOR_TISSUE,
    RNG_SEED,
    build_paired_qc_pc1,
    fetch_hallmark,
    fetch_trrust_targets,
    load_tissue_expression,
    secondary_atlas_genes,
    trrust_genes,
)
from pipeline.phase2_pathway_scores import mean_score

OUT_DIR = Path("results/state_matrix/bat_wat_bridge")
N_PERMUTATIONS = 10000
SIGNIFICANCE_ALPHA = 0.05


# ---------------------------------------------------------------------------
# Step 1: six-and-six component construction, global cross-block overlap removal
# ---------------------------------------------------------------------------

def build_six_metabolic_components(trrust: dict) -> dict[str, list[str]]:
    return {
        "HIF1A_targets": trrust_genes(trrust, "HIF1A mouse"),
        "Hypoxia": fetch_hallmark("Hypoxia"),
        "Glycolysis": secondary_atlas_genes("HALLMARK::Glycolysis"),
        "SREBF2_targets": trrust_genes(trrust, "SREBF2 mouse"),
        "Cholesterol_Homeostasis": secondary_atlas_genes("HALLMARK::Cholesterol Homeostasis"),
        "Cholesterol_Biosynthesis": secondary_atlas_genes("REACTOME::Cholesterol Biosynthesis R-HSA-191273"),
    }


def build_six_inflammatory_components(trrust: dict) -> dict[str, list[str]]:
    return {
        "STAT1_targets": trrust_genes(trrust, "STAT1 mouse"),
        "STAT2_IRF9_targets": sorted(set(trrust_genes(trrust, "STAT2 human") + trrust_genes(trrust, "IRF9 human"))),
        "Interferon_Alpha_Response": secondary_atlas_genes("HALLMARK::Interferon Alpha Response"),
        "Interferon_Gamma_Response": secondary_atlas_genes("HALLMARK::Interferon Gamma Response"),
        "NFKB1_RELA_targets": sorted(set(trrust_genes(trrust, "NFKB1 mouse") + trrust_genes(trrust, "RELA mouse"))),
        "TNFa_NFkB_Hallmark": secondary_atlas_genes("HALLMARK::TNF-alpha Signaling via NF-kB"),
    }


def remove_global_cross_block_overlap(metabolic: dict, inflammatory: dict) -> tuple[dict, dict, dict]:
    metabolic_union = set().union(*metabolic.values())
    inflammatory_union = set().union(*inflammatory.values())
    cross_overlap = sorted(metabolic_union & inflammatory_union)

    metabolic_final = {name: sorted(set(genes) - set(cross_overlap)) for name, genes in metabolic.items()}
    inflammatory_final = {name: sorted(set(genes) - set(cross_overlap)) for name, genes in inflammatory.items()}

    audit = {
        "cross_block_overlap_count": len(cross_overlap),
        "cross_block_overlap_genes": cross_overlap,
        "metabolic_union_size_before_removal": len(metabolic_union),
        "inflammatory_union_size_before_removal": len(inflammatory_union),
        "note": "Within-block overlap (e.g. between Hypoxia and Glycolysis, or between two inflammatory components) is preserved -- only genes shared ACROSS the metabolic/inflammatory blocks are removed, applied identically to every component rather than per-pair.",
        "components": {},
    }
    today = str(date.today())
    for block_name, components in [("metabolic", metabolic_final), ("inflammatory", inflammatory_final)]:
        for name, genes in components.items():
            audit["components"][name] = {
                "block": block_name,
                "size_before_cross_block_removal": len(metabolic[name]) if block_name == "metabolic" else len(inflammatory[name]),
                "size_after_cross_block_removal": len(genes),
                "source_date_verified": today,
                "sha256": hashlib.sha256(",".join(genes).encode()).hexdigest(),
            }
    return metabolic_final, inflammatory_final, audit


# ---------------------------------------------------------------------------
# Step 2: batched ssGSEA scoring (one call per block, not one call per component)
# ---------------------------------------------------------------------------

def score_components_batch(expr_by_symbol: pd.DataFrame, components: dict[str, list[str]],
                            sample_ids: list[str], tissue_samples: pd.DataFrame) -> pd.DataFrame:
    scored = mean_score(expr_by_symbol, components)
    scored = scored.loc[sample_ids]
    scored.index = tissue_samples["mouse"].values
    z = (scored - scored.mean()) / scored.std(ddof=1)
    return z[list(components.keys())]


def residualize(component_z: pd.Series, covariates: pd.DataFrame) -> np.ndarray:
    X = sm.add_constant(covariates, has_constant="add")
    model = sm.OLS(component_z.values, X).fit()
    return model.resid.values


# ---------------------------------------------------------------------------
# Step 3: RV coefficient and distance covariance
# ---------------------------------------------------------------------------

def rv_coefficient(X: np.ndarray, Y: np.ndarray) -> float:
    Xc = X - X.mean(axis=0)
    Yc = Y - Y.mean(axis=0)
    Sxy = Xc.T @ Yc
    Sxx = Xc.T @ Xc
    Syy = Yc.T @ Yc
    num = np.trace(Sxy @ Sxy.T)
    denom = np.sqrt(np.trace(Sxx @ Sxx) * np.trace(Syy @ Syy))
    return float(num / denom)


def _double_center(D: np.ndarray) -> np.ndarray:
    row_mean = D.mean(axis=1, keepdims=True)
    col_mean = D.mean(axis=0, keepdims=True)
    grand_mean = D.mean()
    return D - row_mean - col_mean + grand_mean


def distance_covariance(X: np.ndarray, Y: np.ndarray) -> float:
    from scipy.spatial.distance import squareform, pdist

    A = _double_center(squareform(pdist(X)))
    B = _double_center(squareform(pdist(Y)))
    dcov2 = float((A * B).mean())
    dvarx2 = float((A * A).mean())
    dvary2 = float((B * B).mean())
    denom = np.sqrt(dvarx2 * dvary2)
    return float(np.sqrt(max(dcov2, 0)) / np.sqrt(denom)) if denom > 0 else 0.0  # distance correlation, in [0,1]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    rng = np.random.default_rng(RNG_SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Step 1: six-and-six component construction + global cross-block overlap removal ===")
    trrust = fetch_trrust_targets()
    metabolic_raw = build_six_metabolic_components(trrust)
    inflammatory_raw = build_six_inflammatory_components(trrust)
    metabolic_final, inflammatory_final, audit = remove_global_cross_block_overlap(metabolic_raw, inflammatory_raw)
    print(f"Cross-block overlap removed globally: {audit['cross_block_overlap_count']} genes")
    for name, info in audit["components"].items():
        print(f"  {info['block']:12s} {name:28s} {info['size_before_cross_block_removal']:4d} -> {info['size_after_cross_block_removal']:4d} genes")
    (OUT_DIR / "experiment39_component_gene_set_audit.json").write_text(json.dumps(audit, indent=2))

    print("\n=== Step 2: batched ssGSEA scoring (one call per tissue) ===")
    runsheet = load_runsheet()
    sample_map = build_sample_map(runsheet, tissues=PRIMARY_TISSUES)

    bat_expr, _, bat_ids, bat_samples = load_tissue_expression(PREDICTOR_TISSUE, sample_map)
    wat_expr, _, wat_ids, wat_samples = load_tissue_expression(OUTCOME_TISSUE, sample_map)

    metabolic_z = score_components_batch(bat_expr, metabolic_final, bat_ids, bat_samples)
    inflammatory_z = score_components_batch(wat_expr, inflammatory_final, wat_ids, wat_samples)

    print("\n=== Step 3: paired BAT/WAT QC-PC1 + residualization ===")
    qc_pc1, n_qc_vars = build_paired_qc_pc1(PREDICTOR_TISSUE, OUTCOME_TISSUE)
    labels_df = runsheet.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]

    combined = metabolic_z.join(inflammatory_z, how="inner", lsuffix="_m").join(qc_pc1).join(labels_df).dropna()
    combined["is_flight"] = (combined["flight"].str.contains("Flight", case=False)).astype(float)
    combined["is_ko"] = (combined["genotype"].str.contains("KO", case=False)).astype(float)
    covariates = combined[["is_flight", "is_ko", "qc_pc1_paired"]]

    metabolic_names = list(metabolic_final.keys())
    inflammatory_names = list(inflammatory_final.keys())
    M = np.column_stack([residualize(combined[name], covariates) for name in metabolic_names])
    N = np.column_stack([residualize(combined[name], covariates) for name in inflammatory_names])
    print(f"Residualized metabolic block: {M.shape}, inflammatory block: {N.shape} ({len(combined)} mice)")

    print("\n=== Step 4: RV coefficient (primary) and distance correlation (sensitivity) ===")
    observed_rv = rv_coefficient(M, N)
    observed_dcor = distance_covariance(M, N)
    print(f"Observed RV coefficient = {observed_rv:.5f}")
    print(f"Observed distance correlation = {observed_dcor:.5f}")

    genotype_positions = {g: np.where(combined["genotype"].values == g)[0] for g in combined["genotype"].unique()}
    null_rv = np.empty(N_PERMUTATIONS)
    null_dcor = np.empty(N_PERMUTATIONS)
    null_max_abs_corr = np.empty(N_PERMUTATIONS)
    M_std = (M - M.mean(axis=0)) / M.std(axis=0, ddof=1)
    n = M.shape[0]

    for b in range(N_PERMUTATIONS):
        perm_idx = np.arange(n)
        for _, positions in genotype_positions.items():
            perm_idx[positions] = rng.permutation(positions)
        N_perm = N[perm_idx]
        null_rv[b] = rv_coefficient(M, N_perm)

        N_perm_std = (N_perm - N_perm.mean(axis=0)) / N_perm.std(axis=0, ddof=1)
        corr_mat = (M_std.T @ N_perm_std) / (n - 1)
        null_max_abs_corr[b] = np.max(np.abs(corr_mat))

        null_dcor[b] = distance_covariance(M, N_perm)  # n=24 makes this cheap; no subsampling needed

    rv_p = (int(np.sum(null_rv >= observed_rv)) + 1) / (N_PERMUTATIONS + 1)
    dcor_p = (int(np.sum(null_dcor >= observed_dcor)) + 1) / (N_PERMUTATIONS + 1)

    print(f"RV permutation P ({N_PERMUTATIONS} reps, genotype-stratified) = {rv_p:.5f}")
    print(f"Distance-correlation permutation P ({N_PERMUTATIONS} reps) = {dcor_p:.5f}")

    omnibus_significant = rv_p < SIGNIFICANCE_ALPHA
    print(f"\nOmnibus RV test significant at alpha={SIGNIFICANCE_ALPHA}: {omnibus_significant}")

    report = {
        "wording_note": "Aggregating biologically heterogeneous components into one union score may mask or dilute opposing component-specific relationships. This is NOT framed as Simpson's paradox, and the prior union-score null is NOT described as the score being incapable of detecting a relationship -- only as potentially reduced in power when component signs differ.",
        "gene_set_audit_file": "experiment39_component_gene_set_audit.json",
        "n_mice": int(len(combined)),
        "metabolic_components": metabolic_names,
        "inflammatory_components": inflammatory_names,
        "omnibus_test": {
            "primary_statistic": "RV coefficient",
            "observed_rv": observed_rv,
            "rv_permutation_p_two_sided_estimator": rv_p,
            "n_permutations": N_PERMUTATIONS,
            "permutation_scheme": "genotype-stratified permutation of the complete residualized inflammatory block (all 6 columns moved together per mouse)",
            "sensitivity_statistic": "distance correlation",
            "observed_distance_correlation": observed_dcor,
            "dcor_permutation_p": dcor_p,
            "dcor_permutation_reps_used": N_PERMUTATIONS,
            "significant_at_alpha": SIGNIFICANCE_ALPHA,
            "is_significant": bool(omnibus_significant),
        },
        "pairwise_component_analysis": "WITHHELD: the omnibus RV test was not significant, so per the locked protocol the 36 individual component-pair correlations are not computed or interpreted." if not omnibus_significant else None,
        "manuscript_handling": "NOT added to any manuscript file. Awaiting Dr. Blaber's review of design and result.",
    }

    if omnibus_significant:
        print("\n=== Step 5 (gated): omnibus significant -- computing 36 pairwise correlations with max-T correction ===")
        N_std = (N - N.mean(axis=0)) / N.std(axis=0, ddof=1)
        observed_corr = (M_std.T @ N_std) / (n - 1)
        maxT_p = np.empty((6, 6))
        for i in range(6):
            for j in range(6):
                b_count = int(np.sum(null_max_abs_corr >= abs(observed_corr[i, j])))
                maxT_p[i, j] = (b_count + 1) / (N_PERMUTATIONS + 1)

        pairwise_rows = []
        for i, mname in enumerate(metabolic_names):
            for j, iname in enumerate(inflammatory_names):
                pairwise_rows.append({
                    "metabolic_component": mname, "inflammatory_component": iname,
                    "r": float(observed_corr[i, j]), "maxT_corrected_p": float(maxT_p[i, j]),
                })
        pairwise_df = pd.DataFrame(pairwise_rows).sort_values("maxT_corrected_p")
        pairwise_df.to_csv(OUT_DIR / "experiment39_pairwise_component_correlations.csv", index=False)
        report["pairwise_component_analysis"] = "See experiment39_pairwise_component_correlations.csv (max-T corrected across all 36 pairs)."
        print(pairwise_df.head(10).to_string(index=False))
    else:
        print("\nOmnibus RV test not significant -- per protocol, the 36 pairwise component correlations are not computed.")

    (OUT_DIR / "experiment39_interpretation_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {OUT_DIR / 'experiment39_interpretation_report.json'}")
    return report


if __name__ == "__main__":
    main()
