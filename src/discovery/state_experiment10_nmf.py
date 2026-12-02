"""Discovery Project reframing -- NMF module discovery ("are there
reproducible biological programs?").

NMF requires non-negative input; this project's pathway features are
signed z-scores by construction, which is why NMF was skipped for
Experiment 2. Fixed here properly rather than skipped again: each
feature (column) is shifted by its own minimum across mice, so every
column becomes >=0 while preserving all relative differences between
mice (a min-shift, not a rescale -- variance and relative spacing are
untouched, only the zero point moves). Run on the QC-corrected 6-tissue
matrix, same input Experiment 8's MOFA+ used, for comparability.

Each of the k NMF components is tested independently for flight/ground
separation (not a joint centroid-distance test the way ordered PCA
components were) since NMF components have no inherent importance
ordering the way principal components do.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import NMF

from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment9_mofa_interpret import program_category_lookup

OUT_DIR = Path("results/state_matrix")
N_COMPONENTS = 5
N_PERMUTATIONS = 2000


def shift_nonnegative(wide: pd.DataFrame) -> pd.DataFrame:
    return wide - wide.min()


def fit_nmf(wide_nonneg: pd.DataFrame, n_components: int = N_COMPONENTS, seed: int = 0):
    model = NMF(n_components=n_components, init="nndsvda", max_iter=2000, random_state=seed)
    w = model.fit_transform(wide_nonneg)  # mice x components
    h = model.components_  # components x features
    scores = pd.DataFrame(w, index=wide_nonneg.index, columns=[f"NMF{i+1}" for i in range(n_components)])
    loadings = pd.DataFrame(h.T, index=wide_nonneg.columns, columns=scores.columns)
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


def component_composition(loadings: pd.DataFrame, component: str, category_lookup: dict[str, str]) -> tuple[pd.Series, pd.Series]:
    tissue = pd.Series([idx.split("::", 1)[0] for idx in loadings.index], index=loadings.index)
    program = pd.Series([idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index], index=loadings.index)
    category = program.map(category_lookup)

    w = loadings[component]  # NMF loadings are already non-negative
    tissue_share = (w.groupby(tissue).sum() / w.sum()).sort_values(ascending=False)
    category_share = (w.groupby(category).sum() / w.sum()).sort_values(ascending=False)
    return tissue_share, category_share


def run_nmf_discovery(seed: int = 0) -> dict:
    wide, labels = residualize_on_qc()
    wide_nonneg = shift_nonnegative(wide)
    scores, loadings, model = fit_nmf(wide_nonneg, seed=seed)
    print(f"NMF reconstruction error: {model.reconstruction_err_:.2f}")

    category_lookup = program_category_lookup()
    rng = np.random.default_rng(seed)

    rows = []
    for component in scores.columns:
        observed, p = component_flight_test(scores, labels, component, rng)
        rows.append({"component": component, "flight_ground_diff": observed, "permutation_p": p})
        print(f"  {component}: diff={observed:.4f}, p={p:.4f}")

    report = pd.DataFrame(rows).sort_values("permutation_p")
    best = report.iloc[0]["component"]
    print(f"\nStrongest flight-separating NMF component: {best}")

    tissue_share, category_share = component_composition(loadings, best, category_lookup)
    print(f"\n{best} tissue composition:")
    print(tissue_share.round(3))
    print(f"\n{best} category composition:")
    print(category_share.round(3))

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    scores.join(labels).to_csv(OUT_DIR / "experiment10_nmf_scores.csv")
    loadings.to_csv(OUT_DIR / "experiment10_nmf_loadings.csv")
    report.to_csv(OUT_DIR / "experiment10_nmf_flight_tests.csv", index=False)
    tissue_share.to_csv(OUT_DIR / "experiment10_nmf_best_component_tissue_composition.csv", header=["share"])
    category_share.to_csv(OUT_DIR / "experiment10_nmf_best_component_category_composition.csv", header=["share"])
    print(f"\nWrote NMF results to {OUT_DIR}")
    return {"report": report, "best_component": best, "tissue_share": tissue_share, "category_share": category_share}


if __name__ == "__main__":
    run_nmf_discovery()
