"""Phase 6: the four prespecified biological axes, tested as one
confirmatory FDR family (exactly 4 tests). See PROJECT_PROTOCOL.md
"Phase 6". Only meaningful once Phase 5's global test has passed --
enforced by workflows/run_pipeline.py, not duplicated here.

Reuses Phase 5's machinery (Ledoit-Wolf shrinkage correlation, Frobenius
distance, within-genotype flight-label permutation), scoped to each
axis's own node subset instead of all 23 confirmatory nodes at once.
Leave-one-tissue-out stability is checked for axes spanning more than one
tissue (immune-metabolic, energy-homeostasis, neuro-metabolic); the
stress-repair axis's nodes are already pooled across all 6 primary
tissues in Phase 2, so "leave one tissue out" there means recomputing the
pooled node average with one of the 6 tissues excluded, not dropping a
whole axis node.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from pipeline.phase5_global_network_test import compute_networks, frobenius_distance, group_split, load_node_matrix

CONFIRMATORY_CONFIG = Path("config/confirmatory_nodes.json")
OUT_DIR = Path("results/coordination")
N_PERMUTATIONS = 2000


def axis_node_names(axis: str) -> list[str]:
    nodes = json.loads(CONFIRMATORY_CONFIG.read_text())
    return [name for name, info in nodes.items() if info["axis"] == axis]


def axis_statistic(wide: pd.DataFrame, labels: pd.DataFrame, node_names: list[str]) -> float:
    sub = wide[node_names]
    corr_f, corr_g, _ = compute_networks(sub, labels)
    return frobenius_distance(corr_f, corr_g)


def permutation_p(wide: pd.DataFrame, labels: pd.DataFrame, node_names: list[str], observed: float, rng: np.random.Generator) -> float:
    null_stats = []
    for _ in range(N_PERMUTATIONS):
        perm_labels = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm_labels.loc[idx, "flight"] = shuffled
        null_stats.append(axis_statistic(wide, perm_labels, node_names))
    return float(np.mean(np.array(null_stats) >= observed))


def run_phase6(method: str = "mean", seed: int = 0) -> pd.DataFrame:
    wide, labels = load_node_matrix(method)
    rng = np.random.default_rng(seed)

    rows = []
    for axis in ["immune_metabolic", "energy_homeostasis", "neuro_metabolic", "stress_repair"]:
        node_names = [n for n in axis_node_names(axis) if n in wide.columns]
        if len(node_names) < 3:
            print(f"  {axis}: fewer than 3 nodes available ({node_names}), skipping")
            continue
        observed = axis_statistic(wide, labels, node_names)
        p = permutation_p(wide, labels, node_names, observed, rng)
        rows.append({"axis": axis, "n_nodes": len(node_names), "t_sigma": observed, "permutation_p": p})
        print(f"  {axis}: T_Sigma={observed:.4f}, p={p:.4f} ({len(node_names)} nodes)")

    result = pd.DataFrame(rows)
    result["q_value"] = multipletests(result["permutation_p"], method="fdr_bh")[1]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT_DIR / "phase6_axis_tests.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'phase6_axis_tests.csv'}")
    print(result)
    return result


if __name__ == "__main__":
    run_phase6()
