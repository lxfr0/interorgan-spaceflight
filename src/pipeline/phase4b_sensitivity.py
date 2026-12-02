"""Phase 4 sensitivity analyses -- added 2026-07-19 after external review of
the Phase 4 pilot result and the Phase 4/Phase 5 discrepancy (Phase 4's
dysregulation score passed overwhelmingly; Phase 5's global covariance/
topology test did not). See the dated addendum in PROJECT_PROTOCOL.md.

Gate 4A (statistical): passed -- see phase4_ground_state_pilot.py.
Gate 4B (technical-identifiability): what this module tests.

Three questions, each a modification of Phase 4's own pipeline (same
ground-state model, same fixed-alpha simplification, same permutation/
bootstrap/LOMO machinery -- only the input feature matrix changes):

1. Mean-shift residualization (decisive): remove each node's own
   genotype x flight (4-cell) group mean before anything else, so no
   node has *any* between-group mean difference left by construction.
   If D's flight effect survives this, it reflects a genuine violation
   of the ground-trained multivariate relationships, not a shared
   additive level shift. If it collapses, Phase 4 was predominantly a
   mean-response signal (which Phase 3's baseline atlas already
   partially captured) rather than something Phase 3 couldn't see.

2. Tissue-exclusion sensitivity: rerun using only the axis 1-3
   confirmatory nodes NOT tied to brown adipose tissue, white adipose
   tissue, or both (the axis-4 pooled nodes are left in as-is for all
   three variants, since Phase 2 already averaged them across all 6
   primary tissues and per-tissue axis-4 breakdowns were not retained --
   a real limitation, documented here rather than silently worked
   around).

3. Clean-QC-tissue-only: rerun using only nodes tied to the tissues that
   passed Phase 1's QC audit with zero flagged variables (Spleen,
   Cerebrum, White adipose tissue -- Temporal Bone happens to contribute
   no axis 1-3 nodes at all) plus the axis-4 pooled nodes.

Each variant reruns select_alphas_once + the full permutation null (a
smaller N_PERMUTATIONS than the primary Phase 4 run, since this is a
sensitivity battery, not the primary claim -- bump it up if a variant
result is borderline).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline.phase4_ground_state_pilot import (
    OUT_DIR,
    alternative_method_agreement,
    bootstrap_stability,
    dysregulation_scores,
    flight_effect_stat,
    ground_state_predictions,
    leave_one_mouse_out_stability,
    load_node_matrix,
    permutation_null,
    select_alphas_once,
)

CONFIRMATORY_CONFIG = Path("config/confirmatory_nodes.json")
N_PERMUTATIONS_SENSITIVITY = 500
N_BOOTSTRAPS_SENSITIVITY = 300


def residualize_on_genotype_and_flight(wide: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    """Remove each node's own (genotype, flight) 4-cell group mean -- unlike
    phase4_ground_state_pilot.residualize_on_genotype, this also removes
    the flight main effect and the genotype:flight interaction, not just
    genotype. Every node has zero mean within every one of the 4 cells
    after this, by construction."""
    out = wide.copy()
    cell = labels["genotype"].astype(str) + "|" + labels["flight"].astype(str)
    for col in wide.columns:
        means = wide[col].groupby(cell).transform("mean")
        out[col] = wide[col] - means
    return out


def run_variant(wide_variant: pd.DataFrame, labels: pd.DataFrame, label: str, seed: int = 0) -> dict:
    ground_mice = labels.index[labels["flight"].str.contains("Ground", case=False)].tolist()
    n_nodes = wide_variant.shape[1]
    if n_nodes < 3:
        print(f"  [{label}] fewer than 3 nodes ({n_nodes}), skipping")
        return {"variant": label, "n_nodes": n_nodes, "skipped": True}

    alphas = select_alphas_once(wide_variant, ground_mice)
    preds = ground_state_predictions(wide_variant, labels, ground_mice, alphas)
    d_scores = dysregulation_scores(wide_variant, preds, ground_mice)
    observed_stat = flight_effect_stat(d_scores, labels)

    rng = np.random.default_rng(seed)
    null_stats = permutation_null(wide_variant, labels, alphas, N_PERMUTATIONS_SENSITIVITY, rng)
    perm_p = float(np.mean(np.abs(null_stats) >= abs(observed_stat)))

    boot_stab = bootstrap_stability(wide_variant, labels, alphas, N_BOOTSTRAPS_SENSITIVITY, rng)
    loo_stab, _ = leave_one_mouse_out_stability(wide_variant, labels, alphas)
    agreement = alternative_method_agreement(wide_variant, labels, ground_mice, preds)

    result = {
        "variant": label,
        "n_nodes": n_nodes,
        "observed_stat": observed_stat,
        "permutation_p": perm_p,
        "bootstrap_stability": boot_stab,
        "loo_mouse_stability": loo_stab,
        "d_correlation_ridge_vs_shrinkage": agreement["d_correlation_ridge_vs_shrinkage"],
        "skipped": False,
    }
    print(f"  [{label}] n_nodes={n_nodes} observed_stat={observed_stat:.4f} perm_p={perm_p:.4f} "
          f"boot_stab={boot_stab:.2f} loo_stab={loo_stab:.2f}")
    return result


def tissue_of_node(node: str, confirmatory: dict) -> str | None:
    return confirmatory[node]["tissue"]


def run_all_sensitivity(method: str = "mean", seed: int = 0) -> pd.DataFrame:
    wide, labels = load_node_matrix(method)
    confirmatory = json.loads(CONFIRMATORY_CONFIG.read_text())
    confirmatory = {k: v for k, v in confirmatory.items() if k in wide.columns}

    results = []

    print("Analysis A: mean-shift residualization (genotype x flight cell means removed)...")
    wide_meanshift = residualize_on_genotype_and_flight(wide, labels)
    results.append(run_variant(wide_meanshift, labels, "mean_shift_residualized", seed))

    print("\nAnalysis B: tissue-exclusion sensitivity...")
    from pipeline.phase4_ground_state_pilot import residualize_on_genotype

    wide_resid = residualize_on_genotype(wide, labels)
    bat_nodes = [n for n in wide.columns if tissue_of_node(n, confirmatory) == "brown adipose tissue"]
    wat_nodes = [n for n in wide.columns if tissue_of_node(n, confirmatory) == "white adipose tissue"]
    results.append(run_variant(wide_resid.drop(columns=bat_nodes), labels, "exclude_BAT", seed))
    results.append(run_variant(wide_resid.drop(columns=wat_nodes), labels, "exclude_WAT", seed))
    results.append(run_variant(wide_resid.drop(columns=bat_nodes + wat_nodes), labels, "exclude_BAT_and_WAT", seed))

    print("\nAnalysis C: clean-QC-tissue-only (Spleen, Cerebrum, White adipose, + pooled axis-4 nodes)...")
    clean_tissues = {"Spleen", "Cerebrum", "white adipose tissue"}
    clean_nodes = [n for n in wide.columns if tissue_of_node(n, confirmatory) is None or tissue_of_node(n, confirmatory) in clean_tissues]
    results.append(run_variant(wide_resid[clean_nodes], labels, "clean_qc_tissues_only", seed))

    report = pd.DataFrame(results)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "phase4b_sensitivity_report.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'phase4b_sensitivity_report.csv'}")
    print(report)
    return report


if __name__ == "__main__":
    run_all_sensitivity()
