"""MOFA+ robustness across three input variants, per explicit
request: the existing MOFA+ discovery (Experiment 8) was run on exactly
one input (the QC-residualized six-tissue matrix); this establishes
whether Factor1/Factor2 are an artifact of that specific choice by
refitting MOFA+ on two further variants and matching factors across all
three by both loading correlation (on shared tissue/program features)
and animal-score correlation (all three variants share all 24 mice).

Variants:
  A. Raw six complete-coverage tissues (no QC-PC1 residualization).
  B. QC-residualized six tissues (the existing Experiment 8 fit; not
     refit here, just loaded, for direct comparability).
  C. QC-residualized four QC-clean complete-coverage tissues only
     (spleen, cerebrum, temporal bone, white adipose tissue -- the same
     four used in Experiment 4/5's PCA-level tissue-exclusion test).

Run directly:
    python src/discovery/state_experiment35_mofa_robustness_variants.py
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from discovery.state_experiment1_matrix import build_state_matrix
from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment13_score_validation import fit_mofa_on_subset

OUT_DIR = Path("results/state_matrix")
CLEAN_TISSUES = ["Spleen", "Cerebrum", "Temporal_Bone", "white_adipose_tissue"]
FACTOR_COLS = [f"Factor{i}" for i in range(1, 6)]


def restrict_to_tissues(wide: pd.DataFrame, tissues: list[str]) -> pd.DataFrame:
    cols = [c for c in wide.columns if c.split("::")[0] in tissues]
    return wide[cols]


def fit_mofa_custom_views(wide: pd.DataFrame, mice: list[str], view_names: list[str], seed: int = 42):
    """Like state_experiment13_score_validation.fit_mofa_on_subset, but takes
    an explicit view_names list instead of state_experiment8_mofa.build_views'
    hardcoded six-tissue PRIMARY_TISSUE_PREFIXES -- needed for the four-tissue
    variant, where using the hardcoded list would silently create two extra,
    zero-feature views for the excluded tissues."""
    from mofapy2.run.entry_point import entry_point

    sub = wide.loc[mice]
    sample_names = mice
    data, feature_names_by_view = [], {}
    for view in view_names:
        cols = [c for c in sub.columns if c.startswith(view + "::")]
        feature_names_by_view[view] = cols
        data.append([sub.loc[sample_names, cols].values])

    ep = entry_point()
    ep.set_data_options(scale_views=True, center_groups=True)
    ep.set_data_matrix(
        data, views_names=view_names, groups_names=["all_mice"],
        samples_names=[sample_names], features_names=[feature_names_by_view[v] for v in view_names],
    )
    ep.set_model_options(factors=5, ard_weights=True, spikeslab_weights=True)
    ep.set_train_options(iter=1000, convergence_mode="fast", seed=seed, quiet=True, verbose=False)
    ep.build()
    ep.run()

    tmp_file = OUT_DIR / "_mofa_variant_tmp.hdf5"
    ep.save(outfile=str(tmp_file), save_data=False)

    import h5py
    with h5py.File(tmp_file, "r") as f:
        z = f["expectations"]["Z"]["all_mice"][()].T
        sample_out = [s.decode() if isinstance(s, bytes) else s for s in f["samples"]["all_mice"][()]]
        view_names_out = [v.decode() if isinstance(v, bytes) else v for v in f["views"]["views"][()]]
        weights, feat_names = {}, {}
        for view in view_names_out:
            weights[view] = f["expectations"]["W"][view][()].T
            feat_names[view] = [ff.decode() if isinstance(ff, bytes) else ff for ff in f["features"][view][()]]
    tmp_file.unlink(missing_ok=True)

    n_factors = z.shape[1]
    factor_cols = [f"Factor{i + 1}" for i in range(n_factors)]
    scores = pd.DataFrame(z, index=sample_out, columns=factor_cols)
    all_loadings = []
    for view in view_names_out:
        w = pd.DataFrame(weights[view], index=feat_names[view], columns=factor_cols)
        all_loadings.append(w)
    loadings = pd.concat(all_loadings)
    return scores, loadings


def load_reference_variant_b() -> tuple[pd.DataFrame, pd.DataFrame]:
    scores = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)
    factor_cols = [c for c in scores.columns if c.startswith("Factor")]
    loadings = pd.read_csv(OUT_DIR / "experiment8_mofa_loadings.csv", index_col=0)
    return scores[factor_cols], loadings


def match_all_factors(loadings_a: pd.DataFrame, loadings_b: pd.DataFrame,
                       scores_a: pd.DataFrame, scores_b: pd.DataFrame) -> pd.DataFrame:
    """One-to-one match between A's factors and B's factors (Hungarian
    algorithm / scipy linear_sum_assignment on -( |loading_corr| + |score_corr| )),
    so that no two A-factors can be assigned to the same B-factor and no
    A-factor's report row can be silently mistaken for a different B-factor's
    match -- the per-factor independent-argmax version of this function
    (each A-factor picks its own best-correlating B-factor with no
    uniqueness constraint) allowed two different A-factors to both claim the
    same B-factor as their best match, and reading off "the row labeled
    Factor1" is not the same as "the row that matches B's Factor1"; this
    version returns rows indexed unambiguously by which B-factor each is
    assigned to."""
    from scipy.optimize import linear_sum_assignment

    fa_cols = [c for c in loadings_a.columns if c in FACTOR_COLS]
    fb_cols = [c for c in loadings_b.columns if c in FACTOR_COLS]
    common_features = loadings_a.index.intersection(loadings_b.index)
    common_mice = scores_a.index.intersection(scores_b.index)

    load_corr_mat = pd.DataFrame(index=fa_cols, columns=fb_cols, dtype=float)
    score_corr_mat = pd.DataFrame(index=fa_cols, columns=fb_cols, dtype=float)
    for fa in fa_cols:
        load_corr_mat.loc[fa] = loadings_b.loc[common_features, fb_cols].corrwith(
            loadings_a.loc[common_features, fa])
        score_corr_mat.loc[fa] = scores_b.loc[common_mice, fb_cols].corrwith(
            scores_a.loc[common_mice, fa])

    combined = load_corr_mat.abs().values + score_corr_mat.abs().values
    row_ind, col_ind = linear_sum_assignment(-combined)  # maximize combined |corr|

    rows = []
    for i, j in zip(row_ind, col_ind):
        fa, fb = fa_cols[i], fb_cols[j]
        rows.append({
            "factor_in_A": fa, "matched_factor_in_B": fb,
            "loading_corr": load_corr_mat.loc[fa, fb], "score_corr": score_corr_mat.loc[fa, fb],
        })
    result = pd.DataFrame(rows).sort_values("matched_factor_in_B").reset_index(drop=True)
    return result


def main():
    print("=== Variant A: raw (non-QC-residualized) six-tissue matrix ===")
    raw_wide, raw_labels = build_state_matrix()
    raw_wide_6 = restrict_to_tissues(raw_wide, CLEAN_TISSUES + ["Liver", "brown_adipose_tissue"])
    mice_all = raw_wide_6.index.tolist()
    scores_a, loadings_a = fit_mofa_on_subset(raw_wide_6, mice_all, seed=42)
    scores_a.join(raw_labels).to_csv(OUT_DIR / "experiment35_variantA_raw6_scores.csv")
    loadings_a.to_csv(OUT_DIR / "experiment35_variantA_raw6_loadings.csv")

    print("\n=== Variant B: QC-residualized six-tissue matrix (existing Experiment 8 fit) ===")
    scores_b, loadings_b = load_reference_variant_b()

    print("\n=== Variant C: QC-residualized four QC-clean tissues only ===")
    qc_wide, qc_labels = residualize_on_qc()
    qc_wide_4 = restrict_to_tissues(qc_wide, CLEAN_TISSUES)
    mice_4 = qc_wide_4.index.tolist()
    scores_c, loadings_c = fit_mofa_custom_views(qc_wide_4, mice_4, CLEAN_TISSUES, seed=42)
    scores_c.join(qc_labels).to_csv(OUT_DIR / "experiment35_variantC_clean4_scores.csv")
    loadings_c.to_csv(OUT_DIR / "experiment35_variantC_clean4_loadings.csv")

    print("\n=== Matching A -> B (one-to-one, Hungarian assignment) ===")
    match_ab = match_all_factors(loadings_a, loadings_b, scores_a, scores_b)
    print(match_ab.to_string(index=False))
    match_ab.to_csv(OUT_DIR / "experiment35_match_A_to_B.csv", index=False)

    print("\n=== Matching C -> B (one-to-one, Hungarian assignment) ===")
    match_cb = match_all_factors(loadings_c, loadings_b, scores_c, scores_b)
    print(match_cb.to_string(index=False))
    match_cb.to_csv(OUT_DIR / "experiment35_match_C_to_B.csv", index=False)

    def genotype_stratified_flight_test(scores, labels, factor_col, sign, n_perm=2000, seed=0):
        """Permute flight within genotype strata (the project-wide convention),
        on the sign-aligned matched-factor score, using the corrected
        (b+1)/(B+1) Monte Carlo estimator."""
        rng = np.random.default_rng(seed)
        joined = (sign * scores[factor_col]).rename("score").to_frame().join(labels)
        fl_mask = joined["flight"].str.contains("Flight", case=False)
        observed = joined.loc[fl_mask, "score"].mean() - joined.loc[~fl_mask, "score"].mean()
        null = np.empty(n_perm)
        for i in range(n_perm):
            perm = joined["flight"].copy()
            for genotype, idx in joined.groupby("genotype").groups.items():
                perm.loc[idx] = joined.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm_fl_mask = perm.str.contains("Flight", case=False)
            null[i] = joined.loc[perm_fl_mask, "score"].mean() - joined.loc[~perm_fl_mask, "score"].mean()
        b = int(np.sum(np.abs(null) >= abs(observed)))
        p = (b + 1) / (n_perm + 1)
        return observed, p

    summary_rows = []
    for label, match_df, scores_x, labels_x in [
        ("A_raw6_vs_B", match_ab, scores_a, raw_labels),
        ("C_clean4_vs_B", match_cb, scores_c, qc_labels),
    ]:
        for b_target in ["Factor1", "Factor2"]:
            row = match_df[match_df["matched_factor_in_B"] == b_target]
            if row.empty:
                continue
            row = row.iloc[0]
            fa = row["factor_in_A"]
            sign = 1 if row["score_corr"] >= 0 else -1
            diff, p = genotype_stratified_flight_test(scores_x, labels_x, fa, sign)
            summary_rows.append({
                "variant_comparison": label, "target_factor_in_B": b_target,
                "matched_factor": fa, "loading_corr_to_B": row["loading_corr"],
                "score_corr_to_B": row["score_corr"], "sign_applied": sign,
                "flight_ground_diff_sign_aligned": diff,
                "genotype_stratified_flight_permutation_p": p,
            })
    summary = pd.DataFrame(summary_rows)
    print("\n=== Summary: sign-aligned, genotype-stratified flight test on each correctly-matched factor ===")
    print(summary.to_string(index=False))
    summary.to_csv(OUT_DIR / "experiment35_robustness_summary.csv", index=False)


if __name__ == "__main__":
    main()
