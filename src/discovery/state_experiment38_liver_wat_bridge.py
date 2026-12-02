"""LOCKED, EXPLORATORY analysis -- Amendment 1 to the BAT/WAT bridge spec
(config/bat_wat_bridge_amendment1_liver_wat.json), written before any
Liver score in this script was computed. This is a PREVIOUSLY-NAMED
SECONDARY exploratory test (Liver -> WAT was named as the secondary
candidate in config/bat_wat_bridge_spec.json before the BAT -> WAT
result was known), NOT a confirmatory replication of that result. Do
NOT add this analysis, or any number from it, to any manuscript file.

Identical pipeline to state_experiment37_bat_wat_bridge.py, source
tissue changed from brown adipose tissue to Liver; every reusable
function is imported directly from that module rather than
reimplemented, so the two runs are guaranteed to use the same method.

Run directly (after state_experiment37_bat_wat_bridge.py):
    python src/discovery/state_experiment38_liver_wat_bridge.py
"""

__author__ = "Alexander Rahman"
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from common.effect_size import pearson_r_ci
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from common.validation import leave_one_mouse_out
from discovery.state_experiment37_bat_wat_bridge import (
    N_BOOTSTRAPS,
    N_NULL_GENESETS,
    N_PERMUTATIONS,
    OUTCOME_TISSUE,
    RNG_SEED,
    audit_and_make_disjoint,
    build_component_sets,
    build_matched_null_control,
    build_paired_qc_pc1,
    detected_gene_count,
    detection_rate_by_symbol,
    fit_ols,
    freedman_lane_test,
    gene_universe_stats,
    load_tissue_expression,
    lomo_analysis,
    partial_correlation_from_t,
    score_one_gene_set,
    stratified_bootstrap,
)

PREDICTOR_TISSUE = "Liver"
OUT_DIR = Path("results/state_matrix/bat_wat_bridge")
AMENDMENT_PATH = Path("config/bat_wat_bridge_amendment1_liver_wat.json")
ORIGINAL_AUDIT_PATH = OUT_DIR / "experiment37_gene_set_audit.json"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)
    amendment = json.loads(AMENDMENT_PATH.read_text())

    print("=== Step 1: reuse gene sets, assert identical to the original BAT/WAT run ===")
    predictor_components, outcome_components = build_component_sets()
    result = audit_and_make_disjoint(predictor_components, outcome_components)
    predictor_final, outcome_final, audit = result["predictor_final"], result["outcome_final"], result["audit"]

    original_audit = json.loads(ORIGINAL_AUDIT_PATH.read_text())
    assert audit["predictor_final_hash"] == original_audit["predictor_final_hash"], "predictor gene set drifted from the original run"
    assert audit["outcome_final_hash"] == original_audit["outcome_final_hash"], "outcome gene set drifted from the original run"
    print("Confirmed: predictor and outcome gene-set hashes are identical to the original BAT->WAT run.")

    print("\n=== Step 2: score Liver metabolic and WAT inflammatory (primary: ssGSEA) ===")
    runsheet = load_runsheet()
    sample_map = build_sample_map(runsheet, tissues=PRIMARY_TISSUES)

    liver_expr, liver_counts, liver_ids, liver_samples = load_tissue_expression(PREDICTOR_TISSUE, sample_map)
    wat_expr, wat_counts, wat_ids, wat_samples = load_tissue_expression(OUTCOME_TISSUE, sample_map)

    n_liver_detected = detected_gene_count(liver_expr, predictor_final)
    n_wat_detected = detected_gene_count(wat_expr, outcome_final)
    print(f"Predictor genes detected in Liver: {n_liver_detected}/{len(predictor_final)}")
    print(f"Outcome genes detected in WAT: {n_wat_detected}/{len(outcome_final)}")

    liver_score = score_one_gene_set(liver_expr, predictor_final, "Liver_metabolic", liver_ids, liver_samples, method="mean")
    wat_score = score_one_gene_set(wat_expr, outcome_final, "WAT_inflammatory", wat_ids, wat_samples, method="mean")

    print("\n=== Step 3: paired Liver/WAT QC-PC1 ===")
    qc_pc1, n_qc_vars = build_paired_qc_pc1(PREDICTOR_TISSUE, OUTCOME_TISSUE)
    print(f"Paired QC-PC1 built from {n_qc_vars} combined Liver+WAT QC variables")

    labels_df = runsheet.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    df = pd.DataFrame({"BAT_metabolic": liver_score, "WAT_inflammatory": wat_score}).join(qc_pc1).join(labels_df)
    df = df.rename(columns={"BAT_metabolic": "BAT_metabolic"})  # keep the shared FULL_TERMS column name from experiment37
    df = df.dropna()
    df["is_flight"] = (df["flight"].str.contains("Flight", case=False)).astype(float)
    df["is_ko"] = (df["genotype"].str.contains("KO", case=False)).astype(float)
    df.to_csv(OUT_DIR / "experiment38_per_mouse_scores.csv")
    print(f"Analysis dataset: {len(df)} mice")

    print("\n=== Step 4: primary model + Freedman-Lane genotype-stratified permutation ===")
    observed_beta, perm_p, null_betas, full_model = freedman_lane_test(df, rng)
    t_stat = full_model.tvalues["BAT_metabolic"]
    partial_r = partial_correlation_from_t(t_stat, int(full_model.df_resid))
    print(full_model.summary())
    print(f"Observed standardized beta (Liver_metabolic) = {observed_beta:.4f}")
    print(f"Partial correlation = {partial_r:.4f}")
    print(f"Freedman-Lane genotype-stratified permutation P (two-sided, {N_PERMUTATIONS} reps) = {perm_p:.5f}")

    print("\n=== Step 5: bootstrap CI ===")
    boot_betas, ci_lo, ci_hi = stratified_bootstrap(df, rng)
    print(f"Bootstrap 95% CI for beta: [{ci_lo:.4f}, {ci_hi:.4f}] ({len(boot_betas)} successful resamples)")

    print("\n=== Step 6: required diagnostics ===")
    raw_r, raw_p = stats.pearsonr(df["BAT_metabolic"], df["WAT_inflammatory"])
    print(f"Unadjusted Liver-WAT correlation: r={raw_r:.4f}, p={raw_p:.4f}")

    within_group = {}
    for flight_label in df["flight"].unique():
        sub = df[df["flight"] == flight_label]
        r_sub, _ = stats.pearsonr(sub["BAT_metabolic"], sub["WAT_inflammatory"])
        stat = pearson_r_ci(r_sub, len(sub))
        within_group[flight_label] = {"n": len(sub), "r": float(r_sub), "p": stat["p"], "ci_lo": stat["ci_lo"], "ci_hi": stat["ci_hi"]}
        print(f"  within {flight_label} (n={len(sub)}): r={r_sub:.4f}, p={stat['p']:.4f}, 95% CI [{stat['ci_lo']:.4f}, {stat['ci_hi']:.4f}]")

    lomo_betas = lomo_analysis(df)
    lomo_same_sign = float(np.mean(np.sign(lomo_betas) == np.sign(observed_beta)))
    print(f"LOMO beta range: [{lomo_betas.min():.4f}, {lomo_betas.max():.4f}]; {lomo_same_sign * 100:.1f}% preserve the observed sign")

    no_qc_model = fit_ols(df["WAT_inflammatory"].values, df[["BAT_metabolic", "is_flight", "is_ko"]])
    print(f"Without QC_PC1: beta={no_qc_model.params['BAT_metabolic']:.4f}, asymptotic p={no_qc_model.pvalues['BAT_metabolic']:.4f}")

    from pipeline.phase2_pathway_scores import rank_score  # local import to mirror experiment37's alt-scoring diagnostic
    liver_score_alt = score_one_gene_set(liver_expr, predictor_final, "BAT_metabolic", liver_ids, liver_samples, method="rank")
    wat_score_alt = score_one_gene_set(wat_expr, outcome_final, "WAT_inflammatory", wat_ids, wat_samples, method="rank")
    df_alt = pd.DataFrame({"BAT_metabolic": liver_score_alt, "WAT_inflammatory": wat_score_alt}).join(qc_pc1).join(labels_df).dropna()
    df_alt["is_flight"] = (df_alt["flight"].str.contains("Flight", case=False)).astype(float)
    df_alt["is_ko"] = (df_alt["genotype"].str.contains("KO", case=False)).astype(float)
    alt_model = fit_ols(df_alt["WAT_inflammatory"].values, df_alt[["BAT_metabolic", "is_flight", "is_ko", "qc_pc1_paired"]])
    print(f"Alternative (rank) scoring: beta={alt_model.params['BAT_metabolic']:.4f}, asymptotic p={alt_model.pvalues['BAT_metabolic']:.4f}")

    genotype_check = {}
    for genotype_label in df["genotype"].unique():
        sub = df[df["genotype"] == genotype_label]
        r_sub, p_sub = stats.pearsonr(sub["BAT_metabolic"], sub["WAT_inflammatory"])
        genotype_check[genotype_label] = {"n": len(sub), "r": float(r_sub), "p": float(p_sub)}
        print(f"  within {genotype_label} (n={len(sub)}): r={r_sub:.4f}, p={p_sub:.4f}")

    print("\n=== Step 7: matched-null control ===")
    t0 = time.time()
    liver_detection = detection_rate_by_symbol(liver_counts, liver_expr.index)
    wat_detection = detection_rate_by_symbol(wat_counts, wat_expr.index)
    liver_universe = gene_universe_stats(liver_expr, liver_detection)
    wat_universe = gene_universe_stats(wat_expr, wat_detection)
    null_betas_matched, null_p = build_matched_null_control(
        predictor_final, outcome_final, liver_universe, wat_universe, liver_expr, wat_expr,
        liver_ids, liver_samples, wat_ids, wat_samples, qc_pc1, labels_df, observed_beta, rng, n_reps=N_NULL_GENESETS,
    )
    elapsed = time.time() - t0
    print(f"Matched-null control: {len(null_betas_matched)} reps in {elapsed:.1f}s")
    print(f"Matched-null P = {null_p:.4f}")

    print("\n=== Step 8: Holm correction across the BAT and Liver source-tissue family ===")
    bat_p = amendment["multiplicity_correction"]["bat_p_from_original_run"]
    family_p = [bat_p, perm_p]
    reject, adj_p, _, _ = multipletests(family_p, method="holm")
    print(f"Two-test family (BAT, Liver): raw P = {family_p}, Holm-adjusted P = {list(adj_p)}")

    report = {
        "amendment": "config/bat_wat_bridge_amendment1_liver_wat.json",
        "scope_statement": amendment["interpretation_rules"],
        "gene_set_reused_from_original": {
            "predictor_final_hash": audit["predictor_final_hash"],
            "outcome_final_hash": audit["outcome_final_hash"],
            "confirmed_identical_to_experiment37": True,
        },
        "detected_gene_counts": {"predictor_in_Liver": n_liver_detected, "outcome_in_WAT": n_wat_detected},
        "n_mice": len(df),
        "primary_result": {
            "standardized_beta": float(observed_beta),
            "partial_correlation": float(partial_r),
            "freedman_lane_permutation_p_two_sided": float(perm_p),
            "n_permutations": N_PERMUTATIONS,
            "bootstrap_95pct_ci": [ci_lo, ci_hi],
            "n_bootstraps": len(boot_betas),
        },
        "diagnostics": {
            "unadjusted_correlation": {"r": float(raw_r), "p": float(raw_p)},
            "within_group_correlation": within_group,
            "lomo": {"beta_min": float(lomo_betas.min()), "beta_max": float(lomo_betas.max()), "fraction_same_sign": lomo_same_sign},
            "without_qc_pc1": {"beta": float(no_qc_model.params["BAT_metabolic"]), "asymptotic_p": float(no_qc_model.pvalues["BAT_metabolic"])},
            "alternative_rank_scoring": {"beta": float(alt_model.params["BAT_metabolic"]), "asymptotic_p": float(alt_model.pvalues["BAT_metabolic"])},
            "genotype_specific_correlation": genotype_check,
        },
        "matched_null_control": {"n_reps": len(null_betas_matched), "p_value": float(null_p)},
        "holm_family_correction": {
            "family": ["BAT->WAT (experiment37)", "Liver->WAT (experiment38, this run)"],
            "raw_p": [float(bat_p), float(perm_p)],
            "holm_adjusted_p": [float(x) for x in adj_p],
        },
        "manuscript_handling": "NOT added to any manuscript file. Awaiting Dr. Blaber's review of design and result, alongside the BAT->WAT result.",
    }
    (OUT_DIR / "experiment38_interpretation_report.json").write_text(json.dumps(report, indent=2))
    print(f"\nWrote {OUT_DIR / 'experiment38_interpretation_report.json'}")
    return report


if __name__ == "__main__":
    main()
