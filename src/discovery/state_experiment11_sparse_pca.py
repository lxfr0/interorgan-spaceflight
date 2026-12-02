"""Discovery Project reframing -- Sparse PCA: find the minimal feature
set defining the organismal state, rather than a dense loading spread
across all 204 (tissue, program) features the way plain PCA gives.

Same QC-corrected 6-tissue input as MOFA+ (Experiment 8) and NMF
(Experiment 10), so all four methods (PCA, MOFA+, NMF, Sparse PCA) are
comparable on identical data. Alpha (L1 penalty) is swept over a small
grid and picked by the smallest value that keeps each component under
~15 nonzero features (an arbitrary but declared "minimal" threshold,
chosen before looking at which features end up selected -- not tuned to
produce a particular biological answer).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import SparsePCA

from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment9_mofa_interpret import program_category_lookup

OUT_DIR = Path("results/state_matrix")
N_COMPONENTS = 5
N_PERMUTATIONS = 2000
ALPHA_GRID = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 8.0, 16.0]
MAX_NONZERO_TARGET = 15


def choose_alpha(z: pd.DataFrame, seed: int = 0) -> float:
    for alpha in ALPHA_GRID:
        model = SparsePCA(n_components=N_COMPONENTS, alpha=alpha, random_state=seed, max_iter=2000)
        model.fit(z)
        max_nonzero = (model.components_ != 0).sum(axis=1).max()
        print(f"  alpha={alpha}: max nonzero features per component = {max_nonzero}")
        if max_nonzero <= MAX_NONZERO_TARGET:
            return alpha
    return ALPHA_GRID[-1]


def fit_sparse_pca(wide: pd.DataFrame, alpha: float, seed: int = 0):
    z = (wide - wide.mean()) / wide.std(ddof=1)
    model = SparsePCA(n_components=N_COMPONENTS, alpha=alpha, random_state=seed, max_iter=2000).fit(z)
    scores = pd.DataFrame(model.transform(z), index=wide.index, columns=[f"SPC{i+1}" for i in range(N_COMPONENTS)])
    loadings = pd.DataFrame(model.components_.T, index=wide.columns, columns=scores.columns)
    return scores, loadings, model


def component_flight_test(scores: pd.DataFrame, labels: pd.DataFrame, component: str, rng: np.random.Generator) -> tuple[float, float]:
    joined = scores[[component]].join(labels)
    fl = joined.loc[joined["flight"].str.contains("Flight", case=False), component].mean()
    gc = joined.loc[joined["flight"].str.contains("Ground", case=False), component].mean()
    observed = fl - gc
    null = []
    for _ in range(N_PERMUTATIONS):
        perm = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm.loc[idx, "flight"] = shuffled
        j = scores[[component]].join(perm)
        f = j.loc[j["flight"].str.contains("Flight", case=False), component].mean()
        g = j.loc[j["flight"].str.contains("Ground", case=False), component].mean()
        null.append(f - g)
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    p = (b + 1) / (N_PERMUTATIONS + 1)
    return observed, p


def run_sparse_pca_discovery(seed: int = 0) -> dict:
    wide, labels = residualize_on_qc()
    z = (wide - wide.mean()) / wide.std(ddof=1)

    print("Selecting alpha (smallest value with <=15 nonzero features/component)...")
    alpha = choose_alpha(z, seed)
    print(f"Selected alpha={alpha}")

    scores, loadings, model = fit_sparse_pca(wide, alpha, seed)
    category_lookup = program_category_lookup()
    rng = np.random.default_rng(seed)

    rows = []
    for component in scores.columns:
        nonzero = (loadings[component] != 0).sum()
        observed, p = component_flight_test(scores, labels, component, rng)
        rows.append({"component": component, "n_nonzero_features": nonzero, "flight_ground_diff": observed, "permutation_p": p})
        print(f"  {component}: {nonzero} nonzero features, diff={observed:.4f}, p={p:.4f}")

    report = pd.DataFrame(rows).sort_values("permutation_p")
    best = report.iloc[0]["component"]
    print(f"\nStrongest flight-separating sparse component: {best}")

    best_loadings = loadings[best]
    selected = best_loadings[best_loadings != 0].abs().sort_values(ascending=False)
    print(f"\n{best}'s minimal feature set ({len(selected)} features), by |loading|:")
    for feat in selected.index:
        tissue, program = feat.split("::", 1)
        program = program.removeprefix("SEC::")
        category = category_lookup.get(program, "?")
        print(f"  {feat}  (category={category})  loading={loadings.loc[feat, best]:.4f}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    scores.join(labels).to_csv(OUT_DIR / "experiment11_sparsepca_scores.csv")
    loadings.to_csv(OUT_DIR / "experiment11_sparsepca_loadings.csv")
    report.to_csv(OUT_DIR / "experiment11_sparsepca_flight_tests.csv", index=False)
    selected.to_csv(OUT_DIR / "experiment11_sparsepca_best_component_features.csv", header=["abs_loading"])
    print(f"\nWrote Sparse PCA results to {OUT_DIR}")
    return {"report": report, "best_component": best, "selected_features": selected, "alpha": alpha}


if __name__ == "__main__":
    run_sparse_pca_discovery()
