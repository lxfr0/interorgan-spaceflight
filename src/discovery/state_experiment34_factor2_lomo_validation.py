"""True leave-one-mouse-out refit validation for Factor2, mirroring
Experiment 13's Factor1 validation exactly (same refit-and-match
procedure, not just resampling already-fitted scores). Built because the
manuscript's claim that Factor2 is "100% bootstrap/leave-one-mouse-out
stable" previously rested only on the bootstrap-resampling analysis
(Experiment 9) for Factor2 -- Experiment 13's *true* 24x refit was run
only for Factor1. This closes that gap: refit MOFA+ 24 times, once per
held-out mouse, match each refit's factors against the original Factor2
loadings by correlation (handling the factor-identifiability problem the
same way Experiment 13 does), and report direction-stability and match
quality for Factor2 specifically.

Run directly:
    python src/discovery/state_experiment34_factor2_lomo_validation.py
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment13_score_validation import fit_mofa_on_subset, match_factor

OUT_DIR = Path("results/state_matrix")


def run_factor2_lomo_validation(seed: int = 0) -> dict:
    print("Fitting the full-data reference MOFA+ model...")
    from discovery.state_experiment8_mofa import run_mofa as run_mofa_full

    full = run_mofa_full()
    ref_loadings, labels = full["loadings"], full["labels"]
    ref_f2_loadings = ref_loadings["Factor2"]

    wide, _ = residualize_on_qc()
    mice = wide.index.tolist()

    diffs = []
    match_quality = []
    matched_factors = []
    for held_out in mice:
        train_mice = [m for m in mice if m != held_out]
        scores_sub, loadings_sub = fit_mofa_on_subset(wide, train_mice, seed=seed)
        matched_factor, corr = match_factor(loadings_sub, ref_f2_loadings)
        sign = 1 if corr >= 0 else -1
        matched_scores = sign * scores_sub[matched_factor]

        joined = matched_scores.to_frame("score").join(labels.loc[train_mice])
        fl = joined.loc[joined["flight"].str.contains("Flight", case=False), "score"].mean()
        gc = joined.loc[joined["flight"].str.contains("Ground", case=False), "score"].mean()
        diffs.append(fl - gc)
        match_quality.append(abs(corr))
        matched_factors.append(matched_factor)
        print(f"  held out {held_out}: matched {matched_factor} (|r|={abs(corr):.2f}), flight-ground diff={fl - gc:.3f}")

    from common.validation import stability_fraction

    stability = stability_fraction(diffs)
    n_matched_to_factor2 = sum(1 for m in matched_factors if m == "Factor2")
    print(f"\nFactor2 LOMO (true refit + factor-matching) direction-stability: {stability:.3f}")
    print(f"Mean |match correlation| to original Factor2: {np.mean(match_quality):.3f}")
    print(f"Refits whose matched factor was literally 'Factor2': {n_matched_to_factor2} of {len(mice)}")

    pd.DataFrame({
        "held_out_mouse": mice, "flight_ground_diff": diffs,
        "match_quality": match_quality, "matched_factor_label": matched_factors,
    }).to_csv(OUT_DIR / "experiment34_factor2_lomo_refit_results.csv", index=False)

    summary = {
        "factor2_lomo_refit_stability": stability,
        "factor2_lomo_mean_abs_match_corr": float(np.mean(match_quality)),
        "factor2_n_refits_matched_to_factor2_label": n_matched_to_factor2,
        "factor2_n_refits_total": len(mice),
    }
    pd.Series(summary).to_csv(OUT_DIR / "experiment34_factor2_lomo_summary.csv")
    print(f"\nWrote validation summary to {OUT_DIR}")
    return summary


if __name__ == "__main__":
    run_factor2_lomo_validation()
