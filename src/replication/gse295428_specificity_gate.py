"""Bounded Factor 1 specificity gate for the GSE295428 BAT replication.

Requested after the confirmatory robustness battery
(gse295428_replication.py's run_confirmatory_robustness_battery) found that
Factor2/3/5 also reach ceiling significance (two-sided p=0.0556) in BAT, and
that the raw BAT Factor1 score correlates almost perfectly with cell yield
(r=0.88) and total UMI (r=0.83). This script does NOT change any manuscript
claim and does NOT run the expanded-tissue analysis -- it only answers
whether Factor1's specific pathway-to-weight correspondence, and the BAT
signal generally, survive a tighter set of checks:

  1. The actual 8x5 BAT projected-score matrix + pairwise score correlations
     (not loading correlations, which are insufficient -- different loadings
     can still produce correlated scores on this specific dataset).
  2. Each factor's discovery-expected direction, established from OSD-457's
     OWN BAT data (flight-vs-ground, under the identical frozen-projection
     formula) BEFORE looking at GSE295428, replacing the previous script's
     incorrect blanket assumption that "spaceflight > control" is always the
     relevant direction.
  3. A pathway-weight permutation null (100,000 reps): shuffles which of
     Factor1's 34 frozen weights attaches to which BAT pathway (preserving
     the exact weight multiset/norm), holding true sample labels fixed, to
     test whether the actual biological weight-to-pathway correspondence
     outperforms an arbitrary composite with the same weights.
  4. Label-blind PC1 of the 34 BAT pathway z-scores, and its correlation
     with each factor's projected score.
  5. Equal-cell-AND-equal-UMI rarefaction (300 seeds), since equal-cell
     downsampling alone did not address the remaining total_umi_final
     r=0.83 correlation.

Run: python src/replication/gse295428_specificity_gate.py
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from replication.gse295428_replication import (  # noqa: E402
    OUT_DIR, MANIFEST_PATH, RAW_DIR, PRIMARY_QC_VARIANT, QC_VARIANTS,
    load_spec, battery_tissue_samples, load_sample_matrix,
    median_of_ratios_normalize, score_frozen_programs, zscore_within_tissue,
    project_frozen_factor1, exact_age_stratified_permutation,
    build_downsampled_pseudobulk_iteration,
)
from common.effect_size import welch_stats  # noqa: E402

DISCOVERY_SECONDARY_MATRIX = Path("results/pathway_scores/secondary_matrix.csv")
DISCOVERY_LOADINGS = Path("results/state_matrix/experiment8_mofa_loadings.csv")
FACTORS = ["Factor1", "Factor2", "Factor3", "Factor4", "Factor5"]


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def gse295428_bat_z_and_loadings() -> tuple[pd.DataFrame, pd.DataFrame]:
    """GSE295428's own BAT pathway z-scores (34 programs x 8 mice, primary
    QC variant, ssGSEA) and the full Factor1-5 BAT loadings table, both
    computed once and reused across every check below."""
    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv(DISCOVERY_LOADINGS, index_col=0)
    bat_loadings_all = loadings_all[loadings_all["tissue"] == "brown_adipose_tissue"]
    programs = [idx.split("::SEC::", 1)[1] for idx in bat_loadings_all.index]

    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{PRIMARY_QC_VARIANT}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()
    bat_cols = [c for c in pb.columns if c.startswith("BAT_")]
    counts = pb[bat_cols].copy()
    counts.columns = [c.split("_", 1)[1] for c in bat_cols]
    norm = median_of_ratios_normalize(counts)
    scores, _ = score_frozen_programs(norm, programs, secondary_atlas)
    z = zscore_within_tissue(scores)
    return z, bat_loadings_all


def discovery_bat_z_and_labels() -> tuple[pd.DataFrame, pd.Series]:
    """OSD-457's own BAT ('brown adipose tissue') ssGSEA ('mean') pathway
    scores, pivoted to mouse x program, z-scored within tissue (label-blind,
    same convention as GSE295428), with flight/ground labels."""
    df = pd.read_csv(DISCOVERY_SECONDARY_MATRIX)
    bat = df[(df["tissue"] == "brown adipose tissue") & (df["method"] == "mean")].copy()
    bat["program"] = bat["program"].str.replace("^SEC::", "", regex=True)
    wide = bat.pivot(index="mouse", columns="program", values="score")
    z = zscore_within_tissue(wide)
    labels = bat.drop_duplicates("mouse").set_index("mouse")["flight"]
    return z, labels


# ---------------------------------------------------------------------------
# Item 1: 8x5 BAT score matrix + pairwise score correlations
# ---------------------------------------------------------------------------

def build_bat_score_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    z, bat_loadings_all = gse295428_bat_z_and_loadings()
    out = {factor: project_frozen_factor1(z, bat_loadings_all[factor], "BAT") for factor in FACTORS}
    mat = pd.DataFrame(out)
    corr = mat.corr()
    mat.to_csv(OUT_DIR / "bat_5factor_score_matrix.csv")
    corr.to_csv(OUT_DIR / "bat_5factor_score_correlations.csv")
    print("8x5 BAT projected-score matrix:")
    print(mat.to_string())
    print("\nPairwise correlations of the actual projected SCORES (not loadings):")
    print(corr.round(3).to_string())
    return mat, corr


# ---------------------------------------------------------------------------
# Item 2: discovery-aligned direction, effect size, one/two-sided p per factor
# ---------------------------------------------------------------------------

def discovery_expected_directions() -> pd.DataFrame:
    """For each factor, projects OSD-457's OWN BAT z-scores through the
    identical frozen-loadings formula, and reports the sign of
    mean(flight) - mean(ground control) -- established from discovery data
    alone, before any GSE295428 result is consulted."""
    z, labels = discovery_bat_z_and_labels()
    loadings_all = pd.read_csv(DISCOVERY_LOADINGS, index_col=0)
    bat_loadings_all = loadings_all[loadings_all["tissue"] == "brown_adipose_tissue"]

    rows = []
    for factor in FACTORS:
        proj = project_frozen_factor1(z, bat_loadings_all[factor], "BAT")
        lab = labels.reindex(proj.index)
        fl = proj[lab == "Space Flight"]
        gc = proj[lab == "Ground control"]
        diff = fl.mean() - gc.mean()
        rows.append({
            "factor": factor, "discovery_flight_minus_ground_mean_diff": diff,
            "discovery_direction": "flight_higher" if diff > 0 else "ground_higher",
            "n_flight": len(fl), "n_ground": len(gc),
        })
    return pd.DataFrame(rows)


def exact_age_stratified_permutation_both_tails(scores_df: pd.DataFrame) -> dict:
    """Extends exact_age_stratified_permutation with the mirror one-sided
    p (spaceflight < control), needed because the discovery-expected
    direction is not always spaceflight-greater (see discovery_expected_directions)."""
    result = exact_age_stratified_permutation(scores_df)
    # Recompute the null exactly as the wrapped function does, to get the lt-tail count.
    import itertools
    strata = []
    for age, sub in scores_df.groupby("age"):
        animal_ids = sub["animal_id"].tolist()
        n_sf_true = int((sub["treatment"] == "spaceflight").sum())
        combos = list(itertools.combinations(animal_ids, n_sf_true))
        strata.append({"age": age, "animal_ids": animal_ids, "combos": combos,
                        "scores": sub.set_index("animal_id")["factor1_score"]})
    from replication.gse295428_replication import _age_stratified_statistic
    observed_stat = result["observed_age_stratified_mean_diff_spaceflight_minus_control"]
    null_stats = np.array([
        _age_stratified_statistic(scores_df, strata, combo_choice)
        for combo_choice in itertools.product(*[s["combos"] for s in strata])
    ])
    n_total = result["n_total_exact_arrangements"]
    result["one_sided_p_spaceflight_lt_control"] = float(np.sum(null_stats <= observed_stat)) / n_total
    return result


DISCOVERY_ORGANISM_FLIGHT_TESTS = Path("results/state_matrix/experiment9_factor_flight_tests.csv")


def per_factor_discovery_aligned_table() -> pd.DataFrame:
    """NOTE: 'discovery_expected_direction' below is established from a
    BAT-tissue-RESTRICTED re-projection of OSD-457's own BAT samples (see
    discovery_expected_directions()) -- a different, narrower quantity than
    'discovery_organism_level_flight_p', which is the full six-tissue,
    all-animal MOFA factor score's own flight-vs-ground permutation test
    (experiment9_factor_flight_tests.csv), already computed earlier in this
    project and not re-derived here. The organism-level test is what
    determines whether a factor was flight-associated in the original
    manuscript at all; Factor5's organism-level p=0.629 (not significant)
    means its GSE295428 result below should be read as directional
    concordance with a narrow BAT-only re-projection, not as replication of
    a discovery-established flight effect -- Factor5 had no such effect to
    replicate. Factor2's organism-level p=0.0085 (significant) means its
    concordance here is the expected result of testing an already
    flight-associated factor, not an independent new finding."""
    discovery_dir = discovery_expected_directions()
    organism_flight = pd.read_csv(DISCOVERY_ORGANISM_FLIGHT_TESTS).set_index("factor")["permutation_p"]
    z, bat_loadings_all = gse295428_bat_z_and_loadings()
    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    for _, drow in discovery_dir.iterrows():
        factor = drow["factor"]
        proj = project_frozen_factor1(z, bat_loadings_all[factor], "BAT")
        df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
            animal_meta, left_on="animal_id", right_index=True)
        result = exact_age_stratified_permutation_both_tails(df_scores)

        sf = df_scores.loc[df_scores["treatment"] == "spaceflight", "factor1_score"]
        ctrl = df_scores.loc[df_scores["treatment"] == "control", "factor1_score"]
        gse_diff = sf.mean() - ctrl.mean()
        gse_direction = "spaceflight_higher" if gse_diff > 0 else "control_higher"
        aligned = (
            (drow["discovery_direction"] == "flight_higher" and gse_direction == "spaceflight_higher")
            or (drow["discovery_direction"] == "ground_higher" and gse_direction == "control_higher")
        )
        p_discovery_aligned = (result["one_sided_p_spaceflight_gt_control"] if drow["discovery_direction"] == "flight_higher"
                                else result["one_sided_p_spaceflight_lt_control"])
        g = welch_stats(sf, ctrl)
        g_aligned = g["hedges_g"] if drow["discovery_direction"] == "flight_higher" else -g["hedges_g"]

        organism_p = float(organism_flight.loc[factor])
        was_flight_associated_in_discovery = organism_p <= 0.05
        if not was_flight_associated_in_discovery:
            label = "directional_concordance_only (factor was NOT flight-associated in the OSD-457 organism-level test)"
        elif aligned:
            label = "concordant_with_a_pre-existing_discovery_flight_effect"
        else:
            label = "discordant"

        rows.append({
            "factor": factor,
            "discovery_expected_direction_BAT_restricted": drow["discovery_direction"],
            "discovery_flight_minus_ground_BAT_restricted": drow["discovery_flight_minus_ground_mean_diff"],
            "discovery_organism_level_flight_permutation_p": organism_p,
            "gse295428_direction": gse_direction,
            "concordant_with_discovery": aligned,
            "age_stratified_statistic_raw_sf_minus_ctrl": result["observed_age_stratified_mean_diff_spaceflight_minus_control"],
            "hedges_g_discovery_aligned_sign": g_aligned,
            "one_sided_p_discovery_aligned_direction": p_discovery_aligned,
            "two_sided_p": result["two_sided_p"],
            "interpretation": label,
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "factor_specificity_discovery_aligned.csv", index=False)
    print(df.to_string(index=False))
    return df


# ---------------------------------------------------------------------------
# Item 3: pathway-weight permutation null for Factor1 (vectorized, n_perm large)
# ---------------------------------------------------------------------------

def pathway_weight_permutation_null(n_perm: int = 100_000, seed: int = 0) -> dict:
    """Shuffles which of Factor1's 34 frozen BAT weights attaches to which
    pathway (a permutation of assignment -- exact weight multiset and norm
    preserved), holding the true GSE295428 z-scores and true
    spaceflight/control/age labels fixed. Compares the TRUE Factor1-weighted
    age-stratified statistic to this null of "arbitrary same-weight
    composites" -- i.e., does the specific biological pathway<->weight
    correspondence that MOFA learned outperform a random relabeling of the
    same 34 weight magnitudes onto these 34 pathways?"""
    z, bat_loadings_all = gse295428_bat_z_and_loadings()
    w_true = bat_loadings_all["Factor1"].values.astype(float)  # length 34, order matches z.columns
    assert list(bat_loadings_all.index) == [f"brown_adipose_tissue::SEC::{c}" for c in z.columns], \
        "z.columns order must match loadings order for the weight permutation to be valid"
    norm_const = np.sqrt((w_true ** 2).sum())

    manifest = pd.read_csv(MANIFEST_PATH)
    meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]].loc[z.index]

    Z = z.values  # n_animals(8) x 34
    n_animals = Z.shape[0]

    # True observed statistic (discovery-aligned -- Factor1's own pre-declared
    # direction, spaceflight > control, matches the primary replication's frozen hypothesis).
    proj_true = -(Z @ w_true) / norm_const
    df_true = pd.DataFrame({"animal_id": z.index, "factor1_score": proj_true}).merge(
        meta, left_on="animal_id", right_index=True)
    result_true = exact_age_stratified_permutation(df_true)
    observed_stat = result_true["observed_age_stratified_mean_diff_spaceflight_minus_control"]

    # Vectorized null: generate n_perm random permutations of w_true, project all at once.
    rng = np.random.default_rng(seed)
    n_prog = len(w_true)
    perm_idx = np.argsort(rng.random((n_perm, n_prog)), axis=1)
    W_perm = w_true[perm_idx]  # (n_perm, 34)
    proj_all = -(Z @ W_perm.T) / norm_const  # (8, n_perm)

    ages = meta["age"].values
    treatments = meta["treatment"].values
    stratum_diffs = []
    for age_val in np.unique(ages):
        stratum_mask = ages == age_val
        sf_mask = stratum_mask & (treatments == "spaceflight")
        ctrl_mask = stratum_mask & (treatments == "control")
        mean_sf = proj_all[sf_mask, :].mean(axis=0)
        mean_ctrl = proj_all[ctrl_mask, :].mean(axis=0)
        stratum_diffs.append(mean_sf - mean_ctrl)
    null_stats = np.mean(stratum_diffs, axis=0)  # (n_perm,)

    # This is Monte Carlo sampling of an intractable (34! ~ 2.95e38) permutation
    # space, NOT exhaustive enumeration like the primary 36-arrangement exact
    # test -- so the correct estimator is (b+1)/(n_perm+1) (North et al. 1st ed.,
    # avoids a p=0 claim and is the standard unbiased MC p-value estimator),
    # not b/n_perm. An earlier version of this function used the uncorrected
    # b/n_perm estimator; fixed per explicit review feedback. The numerical
    # difference is small at n_perm=100,000 but the estimator itself must be
    # correct.
    b = int(np.sum(null_stats >= observed_stat))
    empirical_p = (b + 1) / (n_perm + 1)
    percentile = float(np.mean(null_stats < observed_stat)) * 100

    out = {
        "n_perm": n_perm, "observed_true_weighting_stat": observed_stat,
        "null_mean": float(null_stats.mean()), "null_std": float(null_stats.std()),
        "null_min": float(null_stats.min()), "null_max": float(null_stats.max()),
        "b_null_ge_observed": b,
        "empirical_p_MC_b_plus_1_over_n_plus_1": empirical_p,
        "observed_percentile_within_null": percentile,
    }
    pd.DataFrame([out]).to_csv(OUT_DIR / "pathway_weight_permutation_null_summary.csv", index=False)
    np.save(OUT_DIR / "pathway_weight_permutation_null_stats.npy", null_stats)
    print("Pathway-weight permutation null (Factor1, BAT, n_perm={}):".format(n_perm))
    for k, v in out.items():
        print(f"  {k}: {v}")
    return out


# ---------------------------------------------------------------------------
# Item 4: label-blind PC1 of the 34 BAT pathway z-scores
# ---------------------------------------------------------------------------

def label_blind_pc1_analysis() -> dict:
    """PC1's sign from SVD is arbitrary and was never pre-declared, so its
    standalone one-sided p is not a valid hypothesis test on its own --
    reported only after applying an explicit, documented, LABEL-FREE
    orientation rule: sign(PC1) is flipped, if needed, so that
    corr(PC1, Factor1_projected_score) >= 0. This is legitimate as a
    label-free anchor because neither PC1 (unsupervised SVD of the pathway
    z-scores) nor Factor1's S_i (a fixed linear projection of the same
    z-scores using frozen, pre-existing OSD-457 weights) references the
    spaceflight/control label at any point -- the anchor is chosen by
    correlating two label-blind quantities against each other, not by
    peeking at treatment. The resulting 'oriented' one-sided p should still
    be read as descriptive (it did not exist as a pre-registered hypothesis
    before this analysis), not as an independent confirmatory test; the
    two-sided p and |r| are the primary, orientation-independent numbers."""
    z, bat_loadings_all = gse295428_bat_z_and_loadings()
    Zc = z.values - z.values.mean(axis=0)  # columns already ~0-mean/unit-std from zscore_within_tissue; re-center defensively
    U, S, Vt = np.linalg.svd(Zc, full_matrices=False)
    pc1_raw = pd.Series(U[:, 0] * S[0], index=z.index)
    variance_explained = float((S[0] ** 2) / (S ** 2).sum())

    score_mat = pd.read_csv(OUT_DIR / "bat_5factor_score_matrix.csv", index_col=0)
    raw_corr_with_factor1 = float(pc1_raw.corr(score_mat["Factor1"]))
    orientation_sign = 1.0 if raw_corr_with_factor1 >= 0 else -1.0
    pc1_oriented = pc1_raw * orientation_sign

    manifest = pd.read_csv(MANIFEST_PATH)
    meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]
    df_pc1 = pd.DataFrame({"animal_id": pc1_oriented.index, "factor1_score": pc1_oriented.values}).merge(
        meta, left_on="animal_id", right_index=True)
    result_pc1 = exact_age_stratified_permutation(df_pc1)

    factor_corrs_raw = {f: float(pc1_raw.corr(score_mat[f])) for f in score_mat.columns}

    out = {
        "pc1_variance_explained": variance_explained,
        "orientation_rule": "sign(PC1) flipped so corr(PC1, Factor1_score) >= 0, chosen label-blind before consulting treatment",
        "orientation_sign_applied": orientation_sign,
        "pc1_two_sided_p_flight_vs_ground": result_pc1["two_sided_p"],
        "pc1_abs_corr_with_Factor1": abs(raw_corr_with_factor1),
        "pc1_one_sided_p_AFTER_factor1_anchored_orientation_descriptive_only": result_pc1["one_sided_p_spaceflight_gt_control"],
        "pc1_observed_stat_oriented": result_pc1["observed_age_stratified_mean_diff_spaceflight_minus_control"],
        **{f"pc1_raw_corr_with_{f}": r for f, r in factor_corrs_raw.items()},
    }
    pd.DataFrame([out]).to_csv(OUT_DIR / "bat_pc1_analysis.csv", index=False)
    pc1_oriented.to_csv(OUT_DIR / "bat_pc1_scores.csv", header=["pc1_score_factor1_anchored_orientation"])
    print("Label-blind PC1 of the 34 BAT pathway z-scores:")
    for k, v in out.items():
        print(f"  {k}: {v}")
    return out


# ---------------------------------------------------------------------------
# Item 5: equal-cell + equal-UMI rarefaction (300 seeds)
# ---------------------------------------------------------------------------

def load_qc_filtered_bat_adata() -> dict:
    import scanpy as sc

    spec = load_spec()
    manifest = pd.read_csv(MANIFEST_PATH)
    sub = battery_tissue_samples(manifest, spec)
    sub = sub[sub["tissue"] == "BAT"]
    p = QC_VARIANTS[PRIMARY_QC_VARIANT]

    qc_adata = {}
    for _, row in sub.iterrows():
        gsm, animal_id = row["gsm"], row["animal_id"]
        adata = load_sample_matrix(RAW_DIR / "BAT", gsm)
        adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
        mask = (
            (adata.obs["n_genes_by_counts"] >= p["min_genes"])
            & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
            & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
        )
        adata_qc = adata[mask].copy()
        if adata_qc.n_obs > 0:
            qc_adata[f"BAT_{animal_id}"] = adata_qc
    return qc_adata


def rarefy_pseudobulk(pb: pd.DataFrame, target_total_umi: int, rng) -> pd.DataFrame:
    """True without-replacement rarefaction: draws target_total_umi reads
    from each sample column's finite population of counted transcripts via
    the multivariate hypergeometric distribution (numpy's Generator method,
    same combinatorics as rarefying an OTU table or scanpy's
    sc.pp.downsample_counts). An earlier version of this function used
    rng.multinomial, which samples WITH replacement (a parametric
    approximation, technically a Poisson-thinning/bootstrap of the
    proportions rather than literal rarefaction of the finite observed
    reads) -- corrected here per explicit review feedback. The two are very
    close numerically whenever target_total_umi is a small fraction of the
    total (as it is here), but multivariate hypergeometric is the exact,
    not-merely-approximate, calculation."""
    out = {}
    for col in pb.columns:
        vec = pb[col].values.astype(np.int64)
        total = int(vec.sum())
        if total < target_total_umi:
            raise AssertionError(f"{col}: total UMI {total} < rarefaction target {target_total_umi}")
        out[col] = rng.multivariate_hypergeometric(vec, target_total_umi)
    return pd.DataFrame(out, index=pb.index)


def run_equal_cell_and_umi_rarefaction(n_seeds: int = 300, target_n_cells: int = 1425,
                                        target_total_umi: int = 2_500_000) -> pd.DataFrame:
    """As run_equal_cell_downsampling, but additionally rarefies each
    seed's equal-cell pseudobulk to a common total UMI (target_total_umi,
    chosen with margin below the smallest expected per-sample total at
    target_n_cells=1425, ~3.1-4.3M -- see pilot calculation in session
    notes) via multinomial resampling, directly testing the remaining
    total_umi_final r=0.83 correlation that equal-cell alone did not
    address."""
    qc_adata = load_qc_filtered_bat_adata()
    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv(DISCOVERY_LOADINGS, index_col=0)
    factor1_loadings = loadings_all.loc[loadings_all["tissue"] == "brown_adipose_tissue", "Factor1"]
    programs = [idx.split("::SEC::", 1)[1] for idx in factor1_loadings.index]
    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    n_skipped = 0
    for seed in range(n_seeds):
        pb = build_downsampled_pseudobulk_iteration(qc_adata, target_n_cells, seed)
        rng = np.random.default_rng(seed + 10_000_000)
        try:
            pb_rarefied = rarefy_pseudobulk(pb, target_total_umi, rng)
        except AssertionError as e:
            n_skipped += 1
            print(f"  seed {seed}: skipped ({e})")
            continue
        pb_rarefied.index = pb_rarefied.index.str.upper()
        pb_rarefied = pb_rarefied.groupby(pb_rarefied.index).sum()
        counts = pb_rarefied.copy()
        counts.columns = [c.split("_", 1)[1] for c in pb_rarefied.columns]
        norm = median_of_ratios_normalize(counts)
        scores, _ = score_frozen_programs(norm, programs, secondary_atlas)
        z = zscore_within_tissue(scores)
        proj = project_frozen_factor1(z, factor1_loadings, "BAT")
        df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
            animal_meta, left_on="animal_id", right_index=True)
        result = exact_age_stratified_permutation(df_scores)
        rows.append({"seed": seed, "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
                     "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"]})
        if seed % 50 == 0:
            print(f"  seed {seed}: one-sided p = {result['one_sided_p_spaceflight_gt_control']:.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "downsampling_equal_cell_and_umi_bat.csv", index=False)
    print(f"\n{n_skipped} seed(s) skipped (rarefaction target infeasible).")
    if len(df):
        frac_sig = (df["one_sided_p"] <= 0.05).mean()
        frac_pos = (df["observed_stat"] > 0).mean()
        print(f"median p={df['one_sided_p'].median():.4f}, IQR=[{df['one_sided_p'].quantile(.25):.4f}, {df['one_sided_p'].quantile(.75):.4f}]")
        print(f"{frac_sig:.1%} of {len(df)} seeds reach p<=0.05; {frac_pos:.1%} preserve spaceflight>control direction")
    return df


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("all", "matrix"):
        print("=== Item 1: 8x5 BAT score matrix + pairwise correlations ===")
        build_bat_score_matrix()
    if stage in ("all", "direction"):
        print("\n=== Item 2: discovery-aligned direction/effect-size/p table ===")
        per_factor_discovery_aligned_table()
    if stage in ("all", "permnull"):
        print("\n=== Item 3: pathway-weight permutation null (100,000 reps) ===")
        pathway_weight_permutation_null(n_perm=100_000)
    if stage in ("all", "pca"):
        print("\n=== Item 4: label-blind PC1 analysis ===")
        label_blind_pc1_analysis()
    if stage in ("all", "rarefaction"):
        print("\n=== Item 5: equal-cell + equal-UMI rarefaction (300 seeds) ===")
        run_equal_cell_and_umi_rarefaction(n_seeds=300)
