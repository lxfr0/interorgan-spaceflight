"""Genuine Freedman-Lane (1983) permutation for testing whether x adds
explanatory power for y beyond nuisance covariates Z: fit the REDUCED
model (y ~ Z, without x), reconstruct a pseudo-response from the
reduced model's fitted values plus a permuted copy of its residuals,
then refit the FULL model (y ~ x + Z) on that pseudo-response and take
the signed t-statistic on x. Repeated across permutations to build a
null distribution, compared against the true full model's observed
t-statistic.

This corrects an anti-conservative shortcut used earlier in this
project's exploratory work (permuting two independently-precomputed
residual vectors -- resid(x~Z) and resid(y~Z) -- directly against each
other, without reconstructing and refitting the full model each time).
That shortcut does not properly propagate covariate-adjustment
uncertainty into the null and can understate P, especially at small n
relative to the number of covariates. See results/state_matrix/
bat_wat_bridge/corrections_2026-07-23.md and the GSE295428 crossmission
review for the full account of where this applied.
"""

__author__ = "Alexander Rahman"
import numpy as np
import pandas as pd
import statsmodels.api as sm


def _fit_reduced_and_full(y: np.ndarray, x: np.ndarray, Z: np.ndarray):
    Z_const = sm.add_constant(Z, has_constant="add")
    reduced = sm.OLS(y, Z_const).fit()

    X_full = np.column_stack([x, Z])
    X_full_const = sm.add_constant(X_full, has_constant="add")
    full = sm.OLS(y, X_full_const).fit()
    return reduced, full, X_full_const


def _partial_r_from_t(t_stat: float, df_resid: int) -> float:
    """Partial correlation of x with y controlling for Z, derived from the
    full model's t-statistic on x -- matches corr(resid(x~Z), resid(y~Z))
    exactly, and is what 'r' has meant throughout this project's other
    covariate-adjusted tests (not the raw, unadjusted corr(x,y))."""
    return float(np.sign(t_stat) * np.sqrt(t_stat ** 2 / (t_stat ** 2 + df_resid)))


def freedman_lane_exact_unrestricted(y: np.ndarray, x: np.ndarray, Z: np.ndarray) -> dict:
    """Exact (exhaustive, not Monte Carlo) enumeration of all n! reduced-
    model-residual permutations -- only tractable for small n (roughly
    n<=9); use freedman_lane_monte_carlo for larger n."""
    from itertools import permutations

    n = len(y)
    reduced, full, X_full_const = _fit_reduced_and_full(y, x, Z)
    yhat_reduced = reduced.fittedvalues
    resid_reduced = reduced.resid
    observed_t = float(full.tvalues[1])  # index 1 = x, since column order is [const, x, *Z]

    perms = list(permutations(range(n)))
    null_t = np.empty(len(perms))
    for i, perm in enumerate(perms):
        y_star = yhat_reduced + resid_reduced[list(perm)]
        m = sm.OLS(y_star, X_full_const).fit()
        null_t[i] = m.tvalues[1]

    n_total = len(null_t)
    return {
        "observed_t": observed_t, "observed_r": _partial_r_from_t(observed_t, int(full.df_resid)),
        "n_total_exact_arrangements": n_total,
        "one_sided_p_negative": float(np.mean(null_t <= observed_t)),
        "two_sided_p": float(np.mean(np.abs(null_t) >= abs(observed_t))),
        "smallest_achievable_one_sided_p": 1.0 / n_total,
        "null_t": null_t,
    }


def freedman_lane_exact_stratified(y: np.ndarray, x: np.ndarray, Z: np.ndarray, strata_labels: np.ndarray) -> dict:
    """Exact enumeration restricted to permutations of the reduced-model
    residuals WITHIN each stratum (e.g. age), refitting the full model
    on each reconstructed pseudo-response."""
    from itertools import permutations, product

    n = len(y)
    reduced, full, X_full_const = _fit_reduced_and_full(y, x, Z)
    yhat_reduced = reduced.fittedvalues
    resid_reduced = reduced.resid
    observed_t = float(full.tvalues[1])

    strata = [np.where(strata_labels == s)[0] for s in np.unique(strata_labels)]
    per_stratum_perms = [list(permutations(s)) for s in strata]

    null_t = []
    for combo in product(*per_stratum_perms):
        perm_idx = np.empty(n, dtype=int)
        for stratum_positions, chosen_order in zip(strata, combo):
            perm_idx[stratum_positions] = chosen_order
        y_star = yhat_reduced + resid_reduced[perm_idx]
        m = sm.OLS(y_star, X_full_const).fit()
        null_t.append(m.tvalues[1])
    null_t = np.array(null_t)

    n_total = len(null_t)
    return {
        "observed_t": observed_t, "observed_r": _partial_r_from_t(observed_t, int(full.df_resid)),
        "n_total_exact_arrangements": n_total,
        "one_sided_p_negative": float(np.mean(null_t <= observed_t)),
        "two_sided_p": float(np.mean(np.abs(null_t) >= abs(observed_t))),
        "smallest_achievable_one_sided_p": 1.0 / n_total,
        "null_t": null_t,
    }


def freedman_lane_monte_carlo(y: np.ndarray, x: np.ndarray, Z: np.ndarray, permute_index_fn, n_perm: int) -> dict:
    """Monte Carlo version for n too large to enumerate exactly.
    permute_index_fn(rng) -> np.ndarray of permuted positions (0..n-1),
    e.g. a flight x genotype stratified shuffle."""
    rng = np.random.default_rng(0)
    reduced, full, X_full_const = _fit_reduced_and_full(y, x, Z)
    yhat_reduced = reduced.fittedvalues
    resid_reduced = reduced.resid
    observed_t = float(full.tvalues[1])

    null_t = np.empty(n_perm)
    for b in range(n_perm):
        perm_idx = permute_index_fn(rng)
        y_star = yhat_reduced + resid_reduced[perm_idx]
        m = sm.OLS(y_star, X_full_const).fit()
        null_t[b] = m.tvalues[1]

    b_two = int(np.sum(np.abs(null_t) >= abs(observed_t)))
    return {
        "observed_t": observed_t, "observed_r": _partial_r_from_t(observed_t, int(full.df_resid)),
        "n_permutations": n_perm,
        "two_sided_p": (b_two + 1) / (n_perm + 1),
        "one_sided_p_negative": (int(np.sum(null_t <= observed_t)) + 1) / (n_perm + 1),
    }
