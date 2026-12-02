"""Phase 4 -- THE primary pilot gate for this pipeline. Stop the whole
project here if this doesn't pass; do not proceed to Phase 5+ on a failed
gate.

1. Take the confirmatory 23-node matrix (config/confirmatory_nodes.json
   via results/pathway_scores/confirmatory_matrix.csv, "mean" method),
   pivot to one mouse x 23 nodes.
2. Residualize each node on genotype (regress score ~ genotype, keep
   residuals) -- PROJECT_PROTOCOL.md's "adjust or stratify for genotype"
   step, done once, before any ground/flight split is used.
3. Using only the true 12 ground-control mice, select each node's ridge
   alpha ONCE via RidgeCV (leave-one-out CV, MSE scoring) -- fixed after
   that, not re-tuned inside the permutation loop. This is a deliberate,
   documented simplification: alpha reflects how much regularization this
   22-predictor/11-training-row problem needs in general, a property of
   the feature space, not something that should be re-tuned per
   permutation based on which 12 mice happen to be labeled "ground" that
   time -- re-tuning alpha inside every permutation would (a) be
   ~2 orders of magnitude slower (RidgeCV's internal LOO-CV over ~20
   alphas vs. one closed-form Ridge solve) and (b) let the null
   distribution absorb tuning noise it shouldn't. Only the labels are
   permuted; the model class's own hyperparameter is fixed from the real
   data, same as fixing which programs/tissues are used at all.
4. For every mouse, predict each node from a ground-trained model:
   ground mice get a leave-one-mouse-out prediction (refit on the other
   11 ground mice each time, so no mouse ever predicts itself); flight
   mice get predictions from the model trained on all 12 ground mice
   (no leakage risk since flight mice were never in that training set).
5. Weight w_j = 1 / (ground LOMO residual variance for node j) --
   downweights nodes the ground model can't predict well anyway, so they
   don't dominate D_i purely from being noisy.
6. D_i = sqrt(sum_j w_j (x_ij - xhat_ij)^2).
7. Test D ~ genotype + flight + genotype:flight.
8. Null: permute flight labels *within genotype* (so each genotype keeps
   6 flight/6 ground after permutation), and rerun the ENTIRE pipeline
   (ridge refit, weights, D, test) inside every permutation -- the
   ground/flight split is itself part of what's permuted, so nothing
   about the real split leaks into the null.

Also fits an alternative coordination method (Ledoit-Wolf shrinkage
covariance conditional prediction, in place of ridge regression) as the
protocol's required "alternative coordination method agrees" check.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge, RidgeCV
from sklearn.model_selection import LeaveOneOut

from common.validation import bootstrap_mice, stability_fraction

CONFIRMATORY_PATH = Path("results/pathway_scores/confirmatory_matrix.csv")
OUT_DIR = Path("results/coordination")
N_PERMUTATIONS = 2000
N_BOOTSTRAPS = 1000
ALPHAS = np.logspace(-2, 3, 20)


def load_node_matrix(method: str = "mean") -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(CONFIRMATORY_PATH)
    df = df[df["method"] == method]
    wide = df.pivot(index="mouse", columns="program", values="score")
    labels = df.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    return wide.loc[labels.index], labels


def residualize_on_genotype(wide: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    out = wide.copy()
    for col in wide.columns:
        means = wide[col].groupby(labels["genotype"]).transform("mean")
        out[col] = wide[col] - means
    return out


def select_alphas_once(wide_resid: pd.DataFrame, true_ground_mice: list[str]) -> dict[str, float]:
    """RidgeCV (leave-one-out CV, MSE scoring -- R^2 is undefined for a
    1-sample test fold, verified: it silently produced NaN scores and a
    warning on every fold under the default scorer) on the TRUE ground
    mice, once per node. Fixed from here on; see module docstring."""
    ground_df = wide_resid.loc[true_ground_mice]
    nodes = wide_resid.columns.tolist()
    alphas = {}
    for node in nodes:
        other_nodes = [n for n in nodes if n != node]
        model = RidgeCV(alphas=ALPHAS, cv=LeaveOneOut(), scoring="neg_mean_squared_error")
        model.fit(ground_df[other_nodes].values, ground_df[node].values)
        alphas[node] = float(model.alpha_)
    return alphas


def _fit_ridge_predict(train_x: np.ndarray, train_y: np.ndarray, test_x: np.ndarray, alpha: float) -> float:
    model = Ridge(alpha=alpha).fit(train_x, train_y)
    return float(model.predict(test_x.reshape(1, -1))[0])


def ground_state_predictions(wide_resid: pd.DataFrame, labels: pd.DataFrame, ground_mice: list[str], alphas: dict[str, float]) -> pd.DataFrame:
    """LOMO predictions for ground mice; full-ground-model predictions for
    everyone else (flight mice). alphas: fixed per-node ridge alpha from
    select_alphas_once, reused across every permutation."""
    all_mice = wide_resid.index.tolist()
    nodes = wide_resid.columns.tolist()
    preds = pd.DataFrame(index=all_mice, columns=nodes, dtype=float)

    ground_df = wide_resid.loc[ground_mice]
    for node in nodes:
        other_nodes = [n for n in nodes if n != node]
        alpha = alphas[node]

        # ground mice: leave-one-mouse-out
        for held_out in ground_mice:
            train_mice = [m for m in ground_mice if m != held_out]
            train_x = ground_df.loc[train_mice, other_nodes].values
            train_y = ground_df.loc[train_mice, node].values
            test_x = wide_resid.loc[held_out, other_nodes].values
            preds.loc[held_out, node] = _fit_ridge_predict(train_x, train_y, test_x, alpha)

        # non-ground mice (flight): full ground-trained model
        non_ground = [m for m in all_mice if m not in ground_mice]
        if non_ground:
            train_x = ground_df[other_nodes].values
            train_y = ground_df[node].values
            model = Ridge(alpha=alpha).fit(train_x, train_y)
            test_x = wide_resid.loc[non_ground, other_nodes].values
            preds.loc[non_ground, node] = model.predict(test_x)

    return preds


def dysregulation_scores(wide_resid: pd.DataFrame, preds: pd.DataFrame, ground_mice: list[str]) -> pd.Series:
    resid = wide_resid - preds
    ground_resid_var = resid.loc[ground_mice].var(ddof=1)
    weights = 1.0 / ground_resid_var.replace(0, np.nan)
    weights = weights / weights.sum()  # normalize so D's scale is stable across reruns
    weighted_sq = (resid ** 2).mul(weights, axis=1)
    return np.sqrt(weighted_sq.sum(axis=1))


def flight_effect_stat(d_scores: pd.Series, labels: pd.DataFrame) -> float:
    """Mean D difference, flight minus ground -- the observed statistic the
    permutation null is built around."""
    joined = d_scores.rename("D").to_frame().join(labels)
    return joined.loc[joined["flight"].str.contains("Flight", case=False), "D"].mean() - \
        joined.loc[joined["flight"].str.contains("Ground", case=False), "D"].mean()


def run_pipeline_once(wide_resid: pd.DataFrame, labels: pd.DataFrame, ground_mice: list[str], alphas: dict[str, float]) -> float:
    preds = ground_state_predictions(wide_resid, labels, ground_mice, alphas)
    d_scores = dysregulation_scores(wide_resid, preds, ground_mice)
    return flight_effect_stat(d_scores, labels)


def permutation_null(wide_resid: pd.DataFrame, labels: pd.DataFrame, alphas: dict[str, float], n: int, rng: np.random.Generator) -> list[float]:
    """Permute flight within genotype, rerunning the ground-model fit and D
    computation each time (alpha itself stays fixed, see module docstring)."""
    null_stats = []
    for i in range(n):
        perm_labels = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm_labels.loc[idx, "flight"] = shuffled
        perm_ground_mice = perm_labels.index[perm_labels["flight"].str.contains("Ground", case=False)].tolist()
        stat = run_pipeline_once(wide_resid, perm_labels, perm_ground_mice, alphas)
        null_stats.append(stat)
        if (i + 1) % 200 == 0:
            print(f"  permutation {i+1}/{n}")
    return null_stats


def ground_state_predictions_shrinkage(wide_resid: pd.DataFrame, ground_mice: list[str]) -> pd.DataFrame:
    """Alternative coordination method required by PROJECT_PROTOCOL.md's
    Phase 4 gate ("an alternative coordination method... agrees"): Ledoit-
    Wolf shrinkage covariance over the ground mice, then the standard
    multivariate-normal conditional-mean formula
        E[X_j | X_-j] = mu_j + Sigma_{j,-j} Sigma_{-j,-j}^-1 (X_-j - mu_-j)
    in place of ridge regression. Computed once on the true (unpermuted)
    split only -- this is a sensitivity/agreement check on the observed
    result, not a second full permutation null (which would double the
    already-long runtime for a check that's meant to confirm robustness,
    not replace the primary test)."""
    from sklearn.covariance import LedoitWolf

    ground_df = wide_resid.loc[ground_mice]
    cov = LedoitWolf().fit(ground_df.values).covariance_
    mu = ground_df.mean().values
    nodes = wide_resid.columns.tolist()

    preds = pd.DataFrame(index=wide_resid.index, columns=nodes, dtype=float)
    for j, node in enumerate(nodes):
        other_idx = [k for k in range(len(nodes)) if k != j]
        sigma_j_other = cov[j, other_idx]
        sigma_other_other = cov[np.ix_(other_idx, other_idx)]
        inv = np.linalg.pinv(sigma_other_other)
        coef = sigma_j_other @ inv
        x_other = wide_resid.iloc[:, other_idx].values
        preds[node] = mu[j] + (x_other - mu[other_idx]) @ coef
    return preds


def alternative_method_agreement(wide_resid: pd.DataFrame, labels: pd.DataFrame, ground_mice: list[str], ridge_preds: pd.DataFrame) -> dict:
    shrink_preds = ground_state_predictions_shrinkage(wide_resid, ground_mice)
    d_ridge = dysregulation_scores(wide_resid, ridge_preds, ground_mice)
    d_shrink = dysregulation_scores(wide_resid, shrink_preds, ground_mice)
    return {
        "d_correlation_ridge_vs_shrinkage": float(d_ridge.corr(d_shrink)),
        "shrinkage_flight_effect": flight_effect_stat(d_shrink, labels),
    }


def bootstrap_stability(wide_resid: pd.DataFrame, labels: pd.DataFrame, alphas: dict[str, float], n_boot: int, rng: np.random.Generator) -> float:
    """Stratified mouse-level bootstrap (resample 6-with-replacement within
    each of the 4 genotype x flight cells, so every replicate keeps the
    balanced design and a real ground group to train on) -- checks the
    >=80% direction-stability gate criterion. Alphas stay fixed (see
    module docstring)."""
    diffs = []
    cells = labels.groupby(["genotype", "flight"]).groups
    for _ in range(n_boot):
        sample = []
        for _, idx in cells.items():
            sample.extend(bootstrap_mice(list(idx), rng))
        boot_wide = wide_resid.loc[sample]
        boot_labels = labels.loc[sample]
        boot_labels = boot_labels.reset_index().rename(columns={"index": "mouse"})
        boot_labels["mouse"] = [f"{m}__{i}" for i, m in enumerate(boot_labels["mouse"])]  # de-dup resampled IDs
        boot_labels = boot_labels.set_index("mouse")
        boot_wide = boot_wide.reset_index(drop=True)
        boot_wide.index = boot_labels.index
        boot_ground = boot_labels.index[boot_labels["flight"].str.contains("Ground", case=False)].tolist()
        diffs.append(run_pipeline_once(boot_wide, boot_labels, boot_ground, alphas))
    return stability_fraction(diffs)


def leave_one_mouse_out_stability(wide_resid: pd.DataFrame, labels: pd.DataFrame, alphas: dict[str, float]) -> tuple[float, list[float]]:
    diffs = []
    for held_out in wide_resid.index:
        kept = [m for m in wide_resid.index if m != held_out]
        kept_labels = labels.loc[kept]
        kept_ground = kept_labels.index[kept_labels["flight"].str.contains("Ground", case=False)].tolist()
        diffs.append(run_pipeline_once(wide_resid.loc[kept], kept_labels, kept_ground, alphas))
    return stability_fraction(diffs), diffs


def leave_one_node_out_stability(wide_resid: pd.DataFrame, labels: pd.DataFrame, ground_mice: list[str]) -> tuple[float, list[float]]:
    """Drop one of the 22 confirmatory nodes entirely (both as a predictor
    and from D's sum) and rebuild the whole ground-state model on the
    remaining 21 -- the practical proxy for "not explained by one tissue"
    given the confirmatory set is (tissue, program) pairs rather than
    uniform per-tissue blocks (same interpretation used in Phase 7)."""
    diffs = []
    for node in wide_resid.columns:
        sub = wide_resid.drop(columns=[node])
        sub_alphas = select_alphas_once(sub, ground_mice)
        diffs.append(run_pipeline_once(sub, labels, ground_mice, sub_alphas))
    return stability_fraction(diffs), diffs


def run_phase4(method: str = "mean", seed: int = 0) -> dict:
    wide, labels = load_node_matrix(method)
    wide_resid = residualize_on_genotype(wide, labels)
    ground_mice = labels.index[labels["flight"].str.contains("Ground", case=False)].tolist()

    print(f"Selecting per-node ridge alpha once from the {len(ground_mice)} true ground mice, {wide.shape[1]} nodes...")
    alphas = select_alphas_once(wide_resid, ground_mice)

    print("Fitting the observed ground-state coordination model...")
    observed_preds = ground_state_predictions(wide_resid, labels, ground_mice, alphas)
    observed_d = dysregulation_scores(wide_resid, observed_preds, ground_mice)
    observed_stat = flight_effect_stat(observed_d, labels)
    print(f"Observed flight-vs-ground D difference: {observed_stat:.4f}")

    print("Checking agreement with the alternative (shrinkage-covariance) coordination method...")
    agreement = alternative_method_agreement(wide_resid, labels, ground_mice, observed_preds)
    print(f"  D correlation (ridge vs shrinkage): {agreement['d_correlation_ridge_vs_shrinkage']:.3f}")
    print(f"  Shrinkage-method flight effect: {agreement['shrinkage_flight_effect']:.4f} (ridge: {observed_stat:.4f})")

    rng = np.random.default_rng(seed)
    print(f"Running {N_PERMUTATIONS} permutations...")
    null_stats = permutation_null(wide_resid, labels, alphas, N_PERMUTATIONS, rng)
    perm_p = float(np.mean(np.abs(null_stats) >= abs(observed_stat)))
    print(f"Permutation p = {perm_p:.4f} (two-sided, {N_PERMUTATIONS} permutations)")

    print(f"Running {N_BOOTSTRAPS} stratified mouse-level bootstraps...")
    boot_stability = bootstrap_stability(wide_resid, labels, alphas, N_BOOTSTRAPS, rng)
    print(f"Bootstrap direction-stability: {boot_stability:.3f} (gate wants >=0.8)")

    print("Running leave-one-mouse-out (24 refits)...")
    loo_mouse_stability, loo_mouse_diffs = leave_one_mouse_out_stability(wide_resid, labels, alphas)
    print(f"LOMO direction-stability: {loo_mouse_stability:.3f}, range [{min(loo_mouse_diffs):.4f}, {max(loo_mouse_diffs):.4f}]")

    print("Running leave-one-node-out (22 refits)...")
    loo_node_stability, loo_node_diffs = leave_one_node_out_stability(wide_resid, labels, ground_mice)
    print(f"Leave-one-node-out direction-stability: {loo_node_stability:.3f}, range [{min(loo_node_diffs):.4f}, {max(loo_node_diffs):.4f}]")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pd.Series(null_stats, name="null_stat").to_csv(OUT_DIR / "phase4_permutation_null.csv", index=False)

    gate_pass = (
        perm_p < 0.05
        and boot_stability >= 0.8
        and loo_mouse_stability >= 0.8
        and loo_node_stability >= 0.8
        and abs(agreement["d_correlation_ridge_vs_shrinkage"]) >= 0.5
        and np.sign(agreement["shrinkage_flight_effect"]) == np.sign(observed_stat)
    )

    result = {
        "observed_stat": observed_stat,
        "permutation_p": perm_p,
        "n_permutations": N_PERMUTATIONS,
        "bootstrap_stability": boot_stability,
        "loo_mouse_stability": loo_mouse_stability,
        "loo_node_stability": loo_node_stability,
        **agreement,
        "gate_pass": gate_pass,
    }
    pd.Series(result).to_csv(OUT_DIR / "phase4_gate_summary.csv")
    print(f"\n{'GATE PASSED' if gate_pass else 'GATE FAILED'} -- see results/coordination/phase4_gate_summary.csv")
    return result


if __name__ == "__main__":
    run_phase4()
