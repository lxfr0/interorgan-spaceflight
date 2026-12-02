"""Discovery Project reframing -- Experiment 2: does a reproducible
organismal state exist, i.e. do flight and ground mice separate in
pathway-score latent space?

Method choice, documented: PCA only, not MOFA+/autoencoder. With n=24
mice and (up to) 272 features, a flexible factor model or autoencoder
would be badly overparameterized (same reasoning this project has
applied throughout -- see PROJECT_PROTOCOL.md's stance against MOFA/deep
learning with 24 animals). NMF was considered but requires non-negative
input and the z-scored pathway features are signed by construction;
skipped rather than force an awkward non-negative reparameterization for
a first-pass discovery check. PCA is run on the 6 primary (full
24-mouse-coverage) tissues only -- Kidney and Mandibular bone (12/24
coverage) would otherwise force dropping 12 mice or imputing, so they're
excluded from this specific analysis, consistent with how they've been
treated as "extended, not primary" throughout this project.

"Does the state exist" is tested properly, not just eyeballed off a
scatter plot: a permutation test (flight labels shuffled within
genotype, same scheme as every other test in this project) on the
Euclidean distance between flight and ground group centroids in the top
-k PC space.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from discovery.state_experiment1_matrix import build_state_matrix

OUT_DIR = Path("results/state_matrix")
PRIMARY_TISSUE_PREFIXES = ["Spleen", "Cerebrum", "Liver", "Temporal_Bone", "brown_adipose_tissue", "white_adipose_tissue"]
N_PCS_FOR_TEST = 3
N_PERMUTATIONS = 2000


def primary_tissue_matrix(wide: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in wide.columns if any(c.startswith(p + "::") for p in PRIMARY_TISSUE_PREFIXES)]
    return wide[cols]


def run_pca(wide: pd.DataFrame, n_components: int = 5) -> tuple[pd.DataFrame, pd.DataFrame, PCA]:
    z = (wide - wide.mean()) / wide.std(ddof=1)
    pca = PCA(n_components=n_components).fit(z)
    scores = pd.DataFrame(pca.transform(z), index=wide.index, columns=[f"PC{i+1}" for i in range(n_components)])
    loadings = pd.DataFrame(pca.components_.T, index=wide.columns, columns=scores.columns)
    return scores, loadings, pca


def centroid_distance(scores: pd.DataFrame, labels: pd.DataFrame, n_pcs: int) -> float:
    joined = scores.iloc[:, :n_pcs].join(labels)
    flight = joined[joined["flight"].str.contains("Flight", case=False)].iloc[:, :n_pcs].mean()
    ground = joined[joined["flight"].str.contains("Ground", case=False)].iloc[:, :n_pcs].mean()
    return float(np.linalg.norm(flight - ground))


def permutation_test(scores: pd.DataFrame, labels: pd.DataFrame, n_pcs: int, rng: np.random.Generator) -> tuple[float, float]:
    observed = centroid_distance(scores, labels, n_pcs)
    null = []
    for _ in range(N_PERMUTATIONS):
        perm_labels = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm_labels.loc[idx, "flight"] = shuffled
        null.append(centroid_distance(scores, perm_labels, n_pcs))
    # Corrected Monte Carlo estimator (b+1)/(B+1), not the naive b/B: the naive form
    # can report an impossible P=0 when no null draw exceeds the observed statistic.
    b = int(np.sum(np.array(null) >= observed))
    p = (b + 1) / (N_PERMUTATIONS + 1)
    return observed, p


def run_experiment2(seed: int = 0) -> dict:
    wide, labels = build_state_matrix()
    wide_primary = primary_tissue_matrix(wide)
    print(f"Using {wide_primary.shape[1]} features from the 6 primary tissues ({wide_primary.shape[0]} mice)")

    scores, loadings, pca = run_pca(wide_primary, n_components=5)
    print(f"Variance explained by PC1-5: {np.round(pca.explained_variance_ratio_, 3).tolist()}")

    rng = np.random.default_rng(seed)
    observed, p = permutation_test(scores, labels, N_PCS_FOR_TEST, rng)
    print(f"Flight-vs-ground centroid distance in PC1-{N_PCS_FOR_TEST} space: {observed:.4f}, permutation p={p:.4f}")

    # per-PC univariate flight effect, for interpretability
    joined = scores.join(labels)
    pc_effects = {}
    for pc in scores.columns:
        fl = joined.loc[joined["flight"].str.contains("Flight", case=False), pc].mean()
        gc = joined.loc[joined["flight"].str.contains("Ground", case=False), pc].mean()
        pc_effects[pc] = fl - gc
    print("Per-PC flight-ground mean difference:", {k: round(v, 3) for k, v in pc_effects.items()})

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    scores.join(labels).to_csv(OUT_DIR / "experiment2_pca_scores.csv")
    loadings.to_csv(OUT_DIR / "experiment2_pca_loadings.csv")
    result = {
        "n_features": wide_primary.shape[1],
        "explained_variance_ratio": pca.explained_variance_ratio_.tolist(),
        "centroid_distance_pc1_3": observed,
        "permutation_p": p,
        "per_pc_flight_effect": pc_effects,
    }
    pd.Series({"n_features": result["n_features"], "centroid_distance_pc1_3": observed, "permutation_p": p}).to_csv(
        OUT_DIR / "experiment2_summary.csv"
    )
    print(f"Wrote {OUT_DIR / 'experiment2_pca_scores.csv'}, loadings, and summary")
    return result


if __name__ == "__main__":
    run_experiment2()
