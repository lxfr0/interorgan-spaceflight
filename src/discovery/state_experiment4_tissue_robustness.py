"""Discovery Project reframing -- the decisive fork-in-the-road
experiment: does the organismal-state
flight/ground separation found in Experiment 2 survive removing the
tissues with detected QC anomalies (BAT, Liver), or does it collapse
like Phase 4's dysregulation score did?

Reuses Experiment 2's exact machinery (PCA on z-scored features,
permutation test on flight/ground centroid distance in top-3 PC space,
within-genotype label permutation) -- only the tissue set going into the
matrix changes. Variants: all 6 primary tissues (baseline, already
computed in Experiment 2); each tissue removed individually; BAT+Liver
removed together; and "QC-clean only" (Spleen, Cerebrum, Temporal Bone,
White adipose -- i.e. the same as removing BAT+Liver, since those are
the only two flagged tissues among the 6 primary ones, listed separately
here for clarity in the output table).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from discovery.state_experiment1_matrix import build_state_matrix
from discovery.state_experiment2_discovery import (
    N_PCS_FOR_TEST,
    PRIMARY_TISSUE_PREFIXES,
    permutation_test,
    run_pca,
)

OUT_DIR = Path("results/state_matrix")


def matrix_for_tissues(wide: pd.DataFrame, tissues: list[str]) -> pd.DataFrame:
    cols = [c for c in wide.columns if any(c.startswith(t + "::") for t in tissues)]
    return wide[cols]


def run_variant(wide: pd.DataFrame, labels: pd.DataFrame, tissues: list[str], label: str, rng: np.random.Generator) -> dict:
    sub = matrix_for_tissues(wide, tissues)
    n_components = min(5, len(tissues) * 2, sub.shape[1] - 1)
    scores, loadings, pca = run_pca(sub, n_components=n_components)
    n_pcs_test = min(N_PCS_FOR_TEST, n_components)
    observed, p = permutation_test(scores, labels, n_pcs_test, rng)
    result = {
        "variant": label,
        "tissues_included": ", ".join(tissues),
        "n_tissues": len(tissues),
        "n_features": sub.shape[1],
        "centroid_distance": observed,
        "permutation_p": p,
    }
    print(f"  [{label}] tissues={tissues} n_features={sub.shape[1]} centroid_dist={observed:.4f} p={p:.4f}")
    return result


def run_tissue_robustness(seed: int = 0) -> pd.DataFrame:
    wide, labels = build_state_matrix()
    rng = np.random.default_rng(seed)
    all_tissues = PRIMARY_TISSUE_PREFIXES

    results = []
    print("Baseline (all 6 primary tissues)...")
    results.append(run_variant(wide, labels, all_tissues, "all_6_tissues", rng))

    print("\nLeave-one-tissue-out...")
    for tissue in all_tissues:
        remaining = [t for t in all_tissues if t != tissue]
        results.append(run_variant(wide, labels, remaining, f"remove_{tissue}", rng))

    print("\nRemove both QC-flagged tissues (BAT + Liver)...")
    clean_only = [t for t in all_tissues if t not in ("brown_adipose_tissue", "Liver")]
    results.append(run_variant(wide, labels, clean_only, "remove_BAT_and_Liver_(QC_clean_only)", rng))

    report = pd.DataFrame(results)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment4_tissue_robustness.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment4_tissue_robustness.csv'}")
    print(report[["variant", "n_tissues", "n_features", "centroid_distance", "permutation_p"]].to_string(index=False))
    return report


if __name__ == "__main__":
    run_tissue_robustness()
