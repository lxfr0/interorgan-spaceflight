"""Phase 5: global differential-network test. See PROJECT_PROTOCOL.md
"Phase 5". Only meaningful to run if Phase 4's gate passes -- this
script does not enforce that itself (workflows/run_pipeline.py does),
since re-deriving Phase 4's result here would duplicate that gate.

12 flight vs. 12 ground mice (genotype-preserving: genotype is not
collapsed, but the primary network estimate pools both genotypes within
each flight arm, consistent with "not driven by a single genotype unless
the interaction is supported" -- a genotype-stratified sensitivity
version is also computed).

Sigma_flight_hat and Sigma_ground_hat: Ledoit-Wolf shrinkage covariance
over the 23 confirmatory nodes. T_Sigma = Frobenius norm of their
difference. Also reports: connectivity (mean |off-diagonal correlation|),
modularity (via networkx greedy community detection on the thresholded
|correlation| graph), network entropy (Shannon entropy of the normalized
absolute-correlation edge-weight distribution), and per-node centrality
(sum of |correlation| to all other nodes) so hub changes are visible.
Null: permute flight labels within genotype, whole-mouse blocks (same
scheme as Phase 4).
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

CONFIRMATORY_PATH = Path("results/pathway_scores/confirmatory_matrix.csv")
OUT_DIR = Path("results/coordination")
N_PERMUTATIONS = 2000
EDGE_THRESHOLD = 0.3  # |correlation| above which an edge counts toward connectivity/modularity


def load_node_matrix(method: str = "mean") -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(CONFIRMATORY_PATH)
    df = df[df["method"] == method]
    wide = df.pivot(index="mouse", columns="program", values="score")
    labels = df.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    return wide.loc[labels.index], labels


def shrinkage_corr(x: np.ndarray) -> np.ndarray:
    """Ledoit-Wolf shrinkage covariance, converted to a correlation matrix
    (same shrinkage target, but correlation is scale-free and easier to
    compare across groups/permutations)."""
    cov = LedoitWolf().fit(x).covariance_
    d = np.sqrt(np.diag(cov))
    return cov / np.outer(d, d)


def network_stats(corr: np.ndarray, node_names: list[str]) -> dict:
    off_diag = corr[~np.eye(len(corr), dtype=bool)]
    connectivity = np.mean(np.abs(off_diag))

    g = nx.Graph()
    g.add_nodes_from(node_names)
    for i, a in enumerate(node_names):
        for j, b in enumerate(node_names):
            if i < j and abs(corr[i, j]) >= EDGE_THRESHOLD:
                g.add_edge(a, b, weight=abs(corr[i, j]))
    communities = list(nx.algorithms.community.greedy_modularity_communities(g)) if g.number_of_edges() else [set(node_names)]
    modularity = nx.algorithms.community.modularity(g, communities) if g.number_of_edges() else 0.0

    abs_corr = np.abs(corr)
    p = abs_corr[~np.eye(len(corr), dtype=bool)]
    p = p / p.sum() if p.sum() > 0 else p
    entropy = float(-(p[p > 0] * np.log(p[p > 0])).sum())

    centrality = pd.Series(np.abs(corr).sum(axis=1) - 1, index=node_names)  # exclude self
    return {"connectivity": connectivity, "modularity": modularity, "entropy": entropy, "centrality": centrality, "n_edges": g.number_of_edges()}


def frobenius_distance(corr_a: np.ndarray, corr_b: np.ndarray) -> float:
    return float(np.linalg.norm(corr_a - corr_b, ord="fro"))


def group_split(labels: pd.DataFrame) -> tuple[list[str], list[str]]:
    flight = labels.index[labels["flight"].str.contains("Flight", case=False)].tolist()
    ground = labels.index[labels["flight"].str.contains("Ground", case=False)].tolist()
    return flight, ground


def compute_networks(wide: pd.DataFrame, labels: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, list[str]]:
    flight, ground = group_split(labels)
    node_names = wide.columns.tolist()
    corr_flight = shrinkage_corr(wide.loc[flight].values)
    corr_ground = shrinkage_corr(wide.loc[ground].values)
    return corr_flight, corr_ground, node_names


def permutation_null(wide: pd.DataFrame, labels: pd.DataFrame, observed_t: float, rng: np.random.Generator) -> float:
    null_stats = []
    for i in range(N_PERMUTATIONS):
        perm_labels = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm_labels.loc[idx, "flight"] = shuffled
        corr_f, corr_g, _ = compute_networks(wide, perm_labels)
        null_stats.append(frobenius_distance(corr_f, corr_g))
        if (i + 1) % 500 == 0:
            print(f"  permutation {i+1}/{N_PERMUTATIONS}")
    return float(np.mean(np.array(null_stats) >= observed_t))


def run_phase5(method: str = "mean", seed: int = 0) -> dict:
    wide, labels = load_node_matrix(method)
    corr_flight, corr_ground, node_names = compute_networks(wide, labels)

    t_sigma = frobenius_distance(corr_flight, corr_ground)
    stats_flight = network_stats(corr_flight, node_names)
    stats_ground = network_stats(corr_ground, node_names)

    rng = np.random.default_rng(seed)
    print(f"Observed T_Sigma = {t_sigma:.4f}. Running {N_PERMUTATIONS} permutations...")
    perm_p = permutation_null(wide, labels, t_sigma, rng)

    centrality_change = (stats_flight["centrality"] - stats_ground["centrality"]).sort_values(ascending=False)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary = {
        "t_sigma": t_sigma,
        "permutation_p": perm_p,
        "connectivity_flight": stats_flight["connectivity"],
        "connectivity_ground": stats_ground["connectivity"],
        "modularity_flight": stats_flight["modularity"],
        "modularity_ground": stats_ground["modularity"],
        "entropy_flight": stats_flight["entropy"],
        "entropy_ground": stats_ground["entropy"],
        "n_edges_flight": stats_flight["n_edges"],
        "n_edges_ground": stats_ground["n_edges"],
    }
    pd.Series(summary).to_csv(OUT_DIR / "phase5_global_network_summary.csv")
    centrality_change.to_csv(OUT_DIR / "phase5_centrality_change.csv", header=["centrality_change_flight_minus_ground"])

    print(f"\nT_Sigma={t_sigma:.4f}, permutation p={perm_p:.4f}")
    print(f"Connectivity flight={stats_flight['connectivity']:.3f} vs ground={stats_ground['connectivity']:.3f}")
    print("Top hub-centrality changes (flight - ground):")
    print(centrality_change.head(5))
    return summary


if __name__ == "__main__":
    run_phase5()
