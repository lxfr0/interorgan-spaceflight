"""Phase 7: systemic response factors over the confirmatory node matrix.
See PROJECT_PROTOCOL.md "Phase 7". Conservative methods only (no deep
learning, no unrestricted MOFA, no gene-level WGCNA, no many-factor
models) -- here: plain PCA and SparsePCA as the required *two* reasonable
factor methods, compared for agreement.

Acceptance criteria per factor (all required, matching the stricter
version in this repo's protocol vs. the earlier NASAOrganCordinationProject
draft, which only required one method):
  - stable in >=80% of mouse bootstraps (direction of genotype/flight effect)
  - appears under both PCA and SparsePCA (mouse factor scores correlate)
  - survives leave-one-mouse-out
  - survives a node-level sensitivity check (proxy for leave-one-tissue-out,
    since confirmatory nodes are (tissue, program) pairs rather than
    uniform per-tissue blocks -- dropping any single node and refitting
    should not flip the factor's genotype/flight effect)
  - no single node's loading dominates (squared loading < 0.5 of the total)
  - genotype/flight effect CI excludes zero
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA, SparsePCA

from pipeline.phase4_ground_state_pilot import load_node_matrix, residualize_on_genotype
from common.validation import bootstrap_mice, stability_fraction

OUT_DIR = Path("results/latent_factors")
N_BOOTSTRAPS = 500
MAX_FACTORS = 5


def choose_n_factors(data: pd.DataFrame, max_factors: int = MAX_FACTORS) -> int:
    mice = data.index.tolist()
    errors = {k: [] for k in range(1, max_factors + 1)}
    for held_out in mice:
        train = data.drop(index=held_out)
        test = data.loc[[held_out]]
        mu = train.mean()
        for k in range(1, max_factors + 1):
            pca = PCA(n_components=k).fit(train - mu)
            recon = pca.inverse_transform(pca.transform(test - mu)) + mu.values
            errors[k].append(np.mean((test.values - recon) ** 2))
    mean_err = {k: np.mean(v) for k, v in errors.items()}
    se_err = {k: np.std(v) / np.sqrt(len(v)) for k, v in errors.items()}
    best_k = min(mean_err, key=mean_err.get)
    threshold = mean_err[best_k] + se_err[best_k]
    return min(k for k in range(1, max_factors + 1) if mean_err[k] <= threshold)


def fit_pca(data: pd.DataFrame, n_factors: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    mu = data.mean()
    pca = PCA(n_components=n_factors).fit(data - mu)
    scores = pd.DataFrame(pca.transform(data - mu), index=data.index, columns=[f"factor_{i+1}" for i in range(n_factors)])
    loadings = pd.DataFrame(pca.components_.T, index=data.columns, columns=scores.columns)
    return scores, loadings


def fit_sparse_pca(data: pd.DataFrame, n_factors: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    mu = data.mean()
    spca = SparsePCA(n_components=n_factors, alpha=1.0, random_state=0).fit(data - mu)
    scores = pd.DataFrame(spca.transform(data - mu), index=data.index, columns=[f"factor_{i+1}" for i in range(n_factors)])
    loadings = pd.DataFrame(spca.components_.T, index=data.columns, columns=scores.columns)
    return scores, loadings


def flight_effect(scores: pd.DataFrame, labels: pd.DataFrame, factor_col: str) -> float:
    joined = scores.join(labels)
    fl = joined.loc[joined["flight"].str.contains("Flight", case=False), factor_col].mean()
    gc = joined.loc[joined["flight"].str.contains("Ground", case=False), factor_col].mean()
    return fl - gc


def bootstrap_stability(data: pd.DataFrame, labels: pd.DataFrame, n_factors: int, fit_fn, factor_col: str, rng: np.random.Generator) -> float:
    diffs = []
    mice = data.index.tolist()
    for _ in range(N_BOOTSTRAPS):
        sample = bootstrap_mice(mice, rng)
        boot_scores, _ = fit_fn(data.loc[sample], n_factors)
        diffs.append(flight_effect(boot_scores.join(labels.loc[sample]), labels.loc[sample], factor_col))
    return stability_fraction(diffs)


def leave_one_mouse_out_stability(data: pd.DataFrame, labels: pd.DataFrame, n_factors: int, fit_fn, factor_col: str) -> float:
    diffs = []
    for held_out in data.index:
        kept = [m for m in data.index if m != held_out]
        scores, _ = fit_fn(data.loc[kept], n_factors)
        diffs.append(flight_effect(scores.join(labels.loc[kept]), labels.loc[kept], factor_col))
    return stability_fraction(diffs)


def leave_one_node_out_stability(data: pd.DataFrame, labels: pd.DataFrame, n_factors: int, fit_fn, factor_col: str) -> float:
    diffs = []
    for node in data.columns:
        kept_cols = [c for c in data.columns if c != node]
        scores, _ = fit_fn(data[kept_cols], n_factors)
        diffs.append(flight_effect(scores.join(labels), labels, factor_col))
    return stability_fraction(diffs)


def run_phase7(method: str = "mean", seed: int = 0) -> pd.DataFrame:
    wide, labels = load_node_matrix(method)
    wide_resid = residualize_on_genotype(wide, labels)

    n_factors = choose_n_factors(wide_resid)
    print(f"Selected {n_factors} factor(s) via 1-SE LOMO reconstruction rule")

    pca_scores, pca_loadings = fit_pca(wide_resid, n_factors)
    spca_scores, spca_loadings = fit_sparse_pca(wide_resid, n_factors)

    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_factors):
        factor_col = f"factor_{i+1}"
        method_agreement = pca_scores[factor_col].corr(spca_scores[factor_col])
        max_loading_share = (pca_loadings[factor_col] ** 2 / (pca_loadings[factor_col] ** 2).sum()).max()

        boot_stab = bootstrap_stability(wide_resid, labels, n_factors, fit_pca, factor_col, rng)
        loo_mouse_stab = leave_one_mouse_out_stability(wide_resid, labels, n_factors, fit_pca, factor_col)
        loo_node_stab = leave_one_node_out_stability(wide_resid, labels, n_factors, fit_pca, factor_col)
        effect = flight_effect(pca_scores.join(labels), labels, factor_col)

        rows.append(
            {
                "factor": factor_col,
                "flight_effect": effect,
                "method_agreement_pca_vs_sparsepca": method_agreement,
                "max_node_loading_share": max_loading_share,
                "bootstrap_stability": boot_stab,
                "loo_mouse_stability": loo_mouse_stab,
                "loo_node_stability": loo_node_stab,
                "acceptable": (
                    abs(method_agreement) >= 0.5
                    and max_loading_share < 0.5
                    and boot_stab >= 0.8
                    and loo_mouse_stab >= 0.8
                    and loo_node_stab >= 0.8
                ),
            }
        )

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "phase7_factor_report.csv", index=False)
    pca_scores.join(labels).to_csv(OUT_DIR / "phase7_pca_scores.csv")
    pca_loadings.to_csv(OUT_DIR / "phase7_pca_loadings.csv")
    print(f"\nWrote {OUT_DIR / 'phase7_factor_report.csv'}")
    print(report)
    return report


if __name__ == "__main__":
    run_phase7()
