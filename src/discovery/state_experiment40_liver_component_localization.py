"""LOCKED, EXPLORATORY -- hierarchical component localization for the
significant Liver metabolic -> WAT inflammatory relationship found in
experiment 38 (standardized beta=-0.578, Holm-adjusted P~0.011). A
four-step locked design, more powerful and interpretable than
immediately testing all 36 Liver-component x WAT-component pairs:

1. Source localization: each of 6 Liver metabolic components vs the
   FIXED WAT inflammatory union score, max-T corrected across 6 tests.
2. Target localization: the FIXED Liver metabolic union vs each of 6
   WAT inflammatory components, max-T corrected across 6 tests.
3. Mechanistic pairing: ONLY for components surviving step 1 or 2,
   test the cross-product of surviving components. Withheld entirely
   if fewer than one component survives on either side.
4. Leave-one-metabolic-component-out sensitivity on the established
   union-vs-union relationship: does removing cholesterol, glycolysis,
   hypoxia, etc. collapse the association, or does it survive broadly?

This script does not connect any result to a specific prior literature
mechanism (e.g. cholesterol suppressing interferon, GSE192709) unless
the decomposition itself identifies that component as the driver --
results are reported neutrally regardless of outcome.

All permutations here are flight x genotype JOINT-stratified (4
cells), correcting the genotype-only stratification used in
experiments 37-39 (see results/state_matrix/bat_wat_bridge/
corrections_2026-07-23.md).

Do NOT add this analysis, or any number from it, to any manuscript
file. See config/bat_wat_bridge_spec.json's manuscript_handling field.

Run directly:
    python src/discovery/state_experiment40_liver_component_localization.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import statsmodels.api as sm

from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from discovery.state_experiment37_bat_wat_bridge import (
    build_component_sets,
    build_paired_qc_pc1,
    fetch_trrust_targets,
    load_tissue_expression,
)
from discovery.state_experiment39_component_omnibus import build_six_inflammatory_components, score_components_batch

OUT_DIR = Path("results/state_matrix/bat_wat_bridge")
LIVER_TISSUE = "Liver"
WAT_TISSUE = "white adipose tissue"
N_PERMUTATIONS = 100000
ALPHA = 0.05
RNG_SEED = 20260723


def residualize(series: pd.Series, covariates: pd.DataFrame) -> np.ndarray:
    X = sm.add_constant(covariates, has_constant="add")
    return sm.OLS(series.values, X).fit().resid.values


def flight_genotype_cells(df: pd.DataFrame) -> dict[str, np.ndarray]:
    key = df["flight"].astype(str) + "||" + df["genotype"].astype(str)
    return {k: np.where(key.values == k)[0] for k in key.unique()}


def permute_within_cells(x: np.ndarray, cells: dict, rng: np.random.Generator) -> np.ndarray:
    perm_idx = np.arange(len(x))
    for _, positions in cells.items():
        perm_idx[positions] = rng.permutation(positions)
    return x[perm_idx]


def maxT_correction(real_stats: np.ndarray, null_matrix: np.ndarray) -> np.ndarray:
    null_max = np.max(np.abs(null_matrix), axis=1)
    n_perm = len(null_max)
    return np.array([(int(np.sum(null_max >= abs(r))) + 1) / (n_perm + 1) for r in real_stats])


def main():
    rng = np.random.default_rng(RNG_SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Setup: fixed Liver metabolic union and fixed WAT inflammatory union ===")
    predictor_components, outcome_components = build_component_sets()
    trrust = fetch_trrust_targets()

    runsheet = load_runsheet()
    sample_map = build_sample_map(runsheet, tissues=PRIMARY_TISSUES)
    liver_expr, _, liver_ids, liver_samples = load_tissue_expression(LIVER_TISSUE, sample_map)
    wat_expr, _, wat_ids, wat_samples = load_tissue_expression(WAT_TISSUE, sample_map)

    metabolic_union_raw = set().union(*predictor_components.values())
    outcome_union_raw = set().union(*outcome_components.values())
    original_overlap = metabolic_union_raw & outcome_union_raw
    liver_union_final = sorted(metabolic_union_raw - original_overlap)
    wat_union_final = sorted(outcome_union_raw - original_overlap)

    liver_union_score = score_components_batch(liver_expr, {"Liver_union": liver_union_final}, liver_ids, liver_samples)["Liver_union"]
    wat_union_score = score_components_batch(wat_expr, {"WAT_union": wat_union_final}, wat_ids, wat_samples)["WAT_union"]

    qc_pc1, n_qc_vars = build_paired_qc_pc1(LIVER_TISSUE, WAT_TISSUE)
    labels_df = runsheet.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]

    base = pd.DataFrame({"Liver_union": liver_union_score, "WAT_union": wat_union_score}).join(qc_pc1).join(labels_df).dropna()
    base["is_flight"] = (base["flight"].str.contains("Flight", case=False)).astype(float)
    base["is_ko"] = (base["genotype"].str.contains("KO", case=False)).astype(float)
    covariates = base[["is_flight", "is_ko", "qc_pc1_paired"]]
    cells = flight_genotype_cells(base)
    print(f"Analysis dataset: {len(base)} mice; flight x genotype cell sizes: { {k: len(v) for k, v in cells.items()} }")

    liver_union_resid = residualize(base["Liver_union"], covariates)
    wat_union_resid = residualize(base["WAT_union"], covariates)

    Z_arr = covariates.values

    def perm_idx_fn(rng_):
        idx = np.arange(len(base))
        for _, positions in cells.items():
            idx[positions] = rng_.permutation(positions)
        return idx

    def fit_reduced(y_arr: np.ndarray):
        Z_const = sm.add_constant(Z_arr, has_constant="add")
        m = sm.OLS(y_arr, Z_const).fit()
        return m.fittedvalues, m.resid

    def fit_full_t(y_arr: np.ndarray, x_arr: np.ndarray) -> float:
        X_full = sm.add_constant(np.column_stack([x_arr, Z_arr]), has_constant="add")
        return float(sm.OLS(y_arr, X_full).fit().tvalues[1])

    print("\n=== Reference: full union-vs-union relationship, GENUINE Freedman-Lane (flight x genotype-constrained) ===")
    liver_union_arr = base["Liver_union"].values
    wat_union_arr = base["WAT_union"].values
    yhat_wat, resid_wat = fit_reduced(wat_union_arr)
    observed_t_ref = fit_full_t(wat_union_arr, liver_union_arr)
    full_null = np.empty(N_PERMUTATIONS)
    for b in range(N_PERMUTATIONS):
        perm_idx = perm_idx_fn(rng)
        y_star = yhat_wat + resid_wat[perm_idx]
        full_null[b] = fit_full_t(y_star, liver_union_arr)
    full_p = (int(np.sum(np.abs(full_null) >= abs(observed_t_ref))) + 1) / (N_PERMUTATIONS + 1)
    df_resid_ref = len(base) - 5  # const + x + is_flight + is_ko + qc_pc1_paired = 5 columns
    full_r = float(np.sign(observed_t_ref) * np.sqrt(observed_t_ref ** 2 / (observed_t_ref ** 2 + df_resid_ref)))
    print(f"Liver union vs WAT union: r={full_r:.4f}, GENUINE Freedman-Lane permutation P={full_p:.5f} ({N_PERMUTATIONS} reps)")

    print("\n=== Step 1: source localization -- 6 Liver metabolic components vs FIXED WAT union (GENUINE Freedman-Lane) ===")
    overlap_1 = set()
    for genes in predictor_components.values():
        overlap_1 |= (set(genes) & set(wat_union_final))
    metabolic_step1 = {name: sorted(set(genes) - overlap_1) for name, genes in predictor_components.items()}
    print(f"Cross-block overlap removed (vs fixed WAT union): {len(overlap_1)} genes")

    metabolic_step1_z = score_components_batch(liver_expr, metabolic_step1, liver_ids, liver_samples)
    metabolic_names = list(metabolic_step1.keys())
    metabolic_arrs = {name: metabolic_step1_z.loc[base.index, name].values for name in metabolic_names}
    metabolic_step1_resid = pd.DataFrame(
        {name: residualize(metabolic_step1_z.loc[base.index, name], covariates) for name in metabolic_names}, index=base.index
    )  # kept for Step 3's reporting/export only, not used as the permutation test statistic anymore

    # Step 1's outcome (WAT_union) is the SAME reduced model as the Reference test above --
    # reused rather than refit, and the SAME permutation draw is shared across all 6 components
    # per replicate so the max-T null reflects one coherent family, not 6 independent ones.
    real_t_step1 = np.array([fit_full_t(wat_union_arr, metabolic_arrs[name]) for name in metabolic_names])
    null_matrix_1 = np.empty((N_PERMUTATIONS, len(metabolic_names)))
    for b in range(N_PERMUTATIONS):
        perm_idx = perm_idx_fn(rng)
        y_star = yhat_wat + resid_wat[perm_idx]
        null_matrix_1[b] = [fit_full_t(y_star, metabolic_arrs[name]) for name in metabolic_names]
    maxT_p_step1 = maxT_correction(real_t_step1, null_matrix_1)
    df_resid_1 = len(base) - 5
    real_r_step1 = np.sign(real_t_step1) * np.sqrt(real_t_step1 ** 2 / (real_t_step1 ** 2 + df_resid_1))

    step1_results = pd.DataFrame({"component": metabolic_names, "r_vs_fixed_WAT_union": real_r_step1, "maxT_corrected_p": maxT_p_step1}).sort_values("maxT_corrected_p")
    print(step1_results.to_string(index=False))
    step1_survivors = step1_results.loc[step1_results["maxT_corrected_p"] < ALPHA, "component"].tolist()
    print(f"Step 1 survivors (maxT p < {ALPHA}): {step1_survivors or 'none'}")

    print("\n=== Step 2: target localization -- FIXED Liver union vs 6 WAT inflammatory components (GENUINE Freedman-Lane) ===")
    inflammatory_components_raw = build_six_inflammatory_components(trrust)
    overlap_2 = set()
    for genes in inflammatory_components_raw.values():
        overlap_2 |= (set(genes) & set(liver_union_final))
    wat_step2 = {name: sorted(set(genes) - overlap_2) for name, genes in inflammatory_components_raw.items()}
    print(f"Cross-block overlap removed (vs fixed Liver union): {len(overlap_2)} genes")

    wat_step2_z = score_components_batch(wat_expr, wat_step2, wat_ids, wat_samples)
    wat_names = list(wat_step2.keys())
    wat_arrs = {name: wat_step2_z.loc[base.index, name].values for name in wat_names}
    wat_step2_resid = pd.DataFrame(
        {name: residualize(wat_step2_z.loc[base.index, name], covariates) for name in wat_names}, index=base.index
    )  # kept for Step 3's reporting/export only

    # Step 2's outcome varies (each WAT component in turn), so each needs its own reduced-model
    # fit; the SAME permutation draw is shared across all 6 outcomes per replicate.
    wat_reduced = {name: fit_reduced(wat_arrs[name]) for name in wat_names}
    real_t_step2 = np.array([fit_full_t(wat_arrs[name], liver_union_arr) for name in wat_names])
    null_matrix_2 = np.empty((N_PERMUTATIONS, len(wat_names)))
    for b in range(N_PERMUTATIONS):
        perm_idx = perm_idx_fn(rng)
        row = []
        for name in wat_names:
            yhat_j, resid_j = wat_reduced[name]
            y_star = yhat_j + resid_j[perm_idx]
            row.append(fit_full_t(y_star, liver_union_arr))
        null_matrix_2[b] = row
    maxT_p_step2 = maxT_correction(real_t_step2, null_matrix_2)
    df_resid_2 = len(base) - 5
    real_r_step2 = np.sign(real_t_step2) * np.sqrt(real_t_step2 ** 2 / (real_t_step2 ** 2 + df_resid_2))

    step2_results = pd.DataFrame({"component": wat_names, "r_vs_fixed_Liver_union": real_r_step2, "maxT_corrected_p": maxT_p_step2}).sort_values("maxT_corrected_p")
    print(step2_results.to_string(index=False))
    step2_survivors = step2_results.loc[step2_results["maxT_corrected_p"] < ALPHA, "component"].tolist()
    print(f"Step 2 survivors (maxT p < {ALPHA}): {step2_survivors or 'none'}")

    print("\n=== Step 3 (corrected): all 36 Liver-component x WAT-component pairs, GENUINE Freedman-Lane max-T across all 36 ===")
    print("Each of the 6 WAT components is its own outcome (own reduced-model refit); each is tested against all 6 metabolic")
    print("predictors (full-model refits) under ONE shared permutation draw per replicate, so the max-T null spans all 36 tests jointly.")
    real_t_36 = np.array([[fit_full_t(wat_arrs[wname], metabolic_arrs[mname]) for wname in wat_names] for mname in metabolic_names])
    null_max_36 = np.empty(N_PERMUTATIONS)
    for b in range(N_PERMUTATIONS):
        perm_idx = perm_idx_fn(rng)
        y_stars = {wname: wat_reduced[wname][0] + wat_reduced[wname][1][perm_idx] for wname in wat_names}
        t_mat_b = np.array([[fit_full_t(y_stars[wname], metabolic_arrs[mname]) for wname in wat_names] for mname in metabolic_names])
        null_max_36[b] = np.max(np.abs(t_mat_b))

    df_resid_3 = len(base) - 5
    pair_rows = []
    for i, m in enumerate(metabolic_names):
        for j, w in enumerate(wat_names):
            t = float(real_t_36[i, j])
            r = float(np.sign(t) * np.sqrt(t ** 2 / (t ** 2 + df_resid_3)))
            b_count = int(np.sum(null_max_36 >= abs(t)))
            p = (b_count + 1) / (N_PERMUTATIONS + 1)
            # Monte Carlo uncertainty on the p-value estimate itself (normal approximation
            # to the binomial proportion b_count/N_PERMUTATIONS), reported per the request
            # to not treat a single MC run's p-value as exact.
            mc_se = float(np.sqrt(p * (1 - p) / N_PERMUTATIONS))
            mc_ci_lo = max(1.0 / (N_PERMUTATIONS + 1), p - 1.96 * mc_se)
            mc_ci_hi = min(1.0, p + 1.96 * mc_se)
            pair_rows.append({
                "liver_component": m, "wat_component": w, "r": r, "all36_maxT_corrected_p": p,
                "mc_se": mc_se, "mc_ci_lo": mc_ci_lo, "mc_ci_hi": mc_ci_hi,
            })
    all36_report = pd.DataFrame(pair_rows).sort_values("all36_maxT_corrected_p")
    all36_report.to_csv(OUT_DIR / "experiment40_step3_all36_pairs.csv", index=False)
    np.save(OUT_DIR / "experiment40_step3_null_max_distribution.npy", null_max_36)
    print(all36_report.to_string(index=False))
    step3_survivors_df = all36_report.loc[all36_report["all36_maxT_corrected_p"] < ALPHA]
    print(f"\nPairs surviving all-36 max-T correction (p<{ALPHA}): {len(step3_survivors_df)}")
    pairwise_report = all36_report

    print("\n=== Step 4 (corrected): leave-one-metabolic-component-out, delta-r with bootstrap CI ===")
    print("Reports the paired difference (full-union r minus reduced-union r) with a 95% bootstrap CI,")
    print("rather than comparing significant-vs-nonsignificant labels across the two conditions.")
    N_BOOTSTRAPS = 10000
    cov_cols = ["is_flight", "is_ko", "qc_pc1_paired"]
    loco_rows = []
    for dropped in predictor_components:
        reduced = {name: genes for name, genes in predictor_components.items() if name != dropped}
        reduced_union_raw = set().union(*reduced.values())
        reduced_final = sorted(reduced_union_raw - (reduced_union_raw & outcome_union_raw))
        reduced_score = score_components_batch(liver_expr, {"reduced": reduced_final}, liver_ids, liver_samples)["reduced"]

        merged = pd.DataFrame({"reduced": reduced_score}).join(
            base[["Liver_union", "WAT_union", "is_flight", "is_ko", "qc_pc1_paired", "flight", "genotype"]]
        ).dropna()

        full_resid = residualize(merged["Liver_union"], merged[cov_cols])
        reduced_resid = residualize(merged["reduced"], merged[cov_cols])
        wat_resid_m = residualize(merged["WAT_union"], merged[cov_cols])
        r_full = float(np.corrcoef(full_resid, wat_resid_m)[0, 1])
        r_reduced = float(np.corrcoef(reduced_resid, wat_resid_m)[0, 1])
        delta_r_observed = r_full - r_reduced

        local_cells = flight_genotype_cells(merged)
        delta_boot = []
        for _ in range(N_BOOTSTRAPS):
            resampled = np.concatenate([rng.choice(positions, size=len(positions), replace=True) for positions in local_cells.values()])
            sub = merged.iloc[resampled]
            sub_cov = sub[cov_cols]
            try:
                f_r = residualize(sub["Liver_union"], sub_cov)
                r_r = residualize(sub["reduced"], sub_cov)
                w_r = residualize(sub["WAT_union"], sub_cov)
                delta_boot.append(np.corrcoef(f_r, w_r)[0, 1] - np.corrcoef(r_r, w_r)[0, 1])
            except Exception:
                continue
        delta_boot = np.array(delta_boot)
        ci_lo, ci_hi = np.percentile(delta_boot, [2.5, 97.5])

        loco_rows.append({
            "dropped_component": dropped, "n_genes_in_reduced_union": len(reduced_final),
            "r_full_union": r_full, "r_reduced_union": r_reduced,
            "delta_r_full_minus_reduced": delta_r_observed,
            "delta_r_bootstrap_ci_lo": float(ci_lo), "delta_r_bootstrap_ci_hi": float(ci_hi),
            "n_bootstraps": len(delta_boot),
        })
        print(f"  drop {dropped:28s}: r_full={r_full:+.4f}, r_reduced={r_reduced:+.4f}, "
              f"delta_r={delta_r_observed:+.4f} (95% CI [{ci_lo:+.4f}, {ci_hi:+.4f}]), {len(reduced_final)} genes remain")

    loco_df = pd.DataFrame(loco_rows)
    loco_df.to_csv(OUT_DIR / "experiment40_step4_leave_one_component_out.csv", index=False)

    report = {
        "wording_note": "RV/one-directional permutation P values elsewhere in this project are upper-tail estimators, not two-sided, since the relevant statistics are nonnegative by construction; ordinary Pearson-r permutation P values here (steps 1/2/4, full-union reference) are genuinely two-sided (|r| compared against |null r|).",
        "methodology_correction": "Reference/Step1/Step2/Step3 now use GENUINE Freedman-Lane (reduced-model reconstruction + full-model refit per permutation, signed t-statistic as the test statistic) rather than the earlier shortcut of permuting two independently-precomputed residual vectors against each other directly -- that shortcut is anti-conservative and understated P at small n. See results/state_matrix/bat_wat_bridge/corrections_2026-07-23.md.",
        "permutation_scheme": "flight x genotype JOINT stratification (4 cells), correcting the genotype-only stratification used in experiments 37-39.",
        "full_union_relationship_this_script": {"r": full_r, "flight_x_genotype_constrained_permutation_p": full_p},
        "step1_source_localization": step1_results.to_dict(orient="records"),
        "step1_survivors": step1_survivors,
        "step2_target_localization": step2_results.to_dict(orient="records"),
        "step2_survivors": step2_survivors,
        "step3_all_36_pairs_maxT_corrected": pairwise_report.to_dict(orient="records"),
        "step3_survivors": step3_survivors_df["liver_component"].str.cat(step3_survivors_df["wat_component"], sep=" x ").tolist(),
        "step4_leave_one_component_out": loco_df.to_dict(orient="records"),
        "manuscript_handling": "NOT added to any manuscript file. Awaiting Dr. Blaber's review of design and result.",
    }
    (OUT_DIR / "experiment40_interpretation_report.json").write_text(json.dumps(report, indent=2, default=str))

    np.save(OUT_DIR / "experiment40_step1_null_matrix.npy", null_matrix_1)
    np.save(OUT_DIR / "experiment40_step2_null_matrix.npy", null_matrix_2)
    np.save(OUT_DIR / "experiment40_full_union_null.npy", full_null)
    metabolic_step1_resid.to_csv(OUT_DIR / "experiment40_metabolic_step1_residuals.csv")
    wat_step2_resid.to_csv(OUT_DIR / "experiment40_wat_step2_residuals.csv")
    (OUT_DIR / "experiment40_component_gene_lists.json").write_text(
        json.dumps({"metabolic_step1_final": metabolic_step1, "wat_step2_final": wat_step2}, indent=2)
    )

    print(f"\nWrote {OUT_DIR / 'experiment40_interpretation_report.json'} and supporting arrays/CSVs")
    return report


if __name__ == "__main__":
    main()
