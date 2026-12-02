"""Leave-one-tissue-out MOFA+ refits and multi-seed refits, per explicit
request, to establish factor robustness beyond the single
QC-residualized six-tissue, single-seed fit used for discovery
(Experiment 8).

Part 1 -- leave-one-tissue-out: refit MOFA+ six times, each time
excluding one of the six complete-coverage tissues (not excluding
mice, unlike Experiment 13/34's leave-one-mouse-out). Matches each
refit's factors against the original Factor1/Factor2 loadings (on the
five shared tissues' features) and animal scores (all 24 mice shared),
then checks whether the matched factor still separates flight from
ground control.

Part 2 -- multi-seed: refit MOFA+ on the full six-tissue matrix under
four additional random seeds (the original discovery fit used seed 42),
matching factors the same way, to rule out a single-seed artifact of
MOFA+'s stochastic variational initialization.

Run directly:
    python src/discovery/state_experiment36_loto_multiseed.py
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment13_score_validation import fit_mofa_on_subset
from discovery.state_experiment35_mofa_robustness_variants import fit_mofa_custom_views

OUT_DIR = Path("results/state_matrix")
PRIMARY_TISSUES_MOFA = ["Spleen", "Cerebrum", "Liver", "Temporal_Bone",
                         "brown_adipose_tissue", "white_adipose_tissue"]
MULTISEED_SEEDS = [1, 7, 123, 2024]


def load_reference() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    scores = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)
    factor_cols = [c for c in scores.columns if c.startswith("Factor")]
    loadings = pd.read_csv(OUT_DIR / "experiment8_mofa_loadings.csv", index_col=0)
    labels = scores[["genotype", "flight"]]
    return scores[factor_cols], loadings, labels


def restrict_to_tissues(wide: pd.DataFrame, tissues: list[str]) -> pd.DataFrame:
    cols = [c for c in wide.columns if c.split("::")[0] in tissues]
    return wide[cols]


def match_and_test(loadings_new: pd.DataFrame, scores_new: pd.DataFrame,
                    ref_loadings: pd.DataFrame, ref_scores: pd.DataFrame,
                    labels: pd.DataFrame, target_factors=("Factor1", "Factor2")) -> list[dict]:
    common_features = loadings_new.index.intersection(ref_loadings.index)
    common_mice = scores_new.index.intersection(ref_scores.index)
    rows = []
    for target in target_factors:
        load_corrs = loadings_new.loc[common_features].corrwith(ref_loadings.loc[common_features, target])
        best_by_load = load_corrs.abs().idxmax()
        score_corrs = scores_new.loc[common_mice].corrwith(ref_scores.loc[common_mice, target])
        best_by_score = score_corrs.abs().idxmax()

        sign = 1 if score_corrs[best_by_score] >= 0 else -1
        matched_scores = sign * scores_new[best_by_score]
        joined = matched_scores.to_frame("score").join(labels)
        fl = joined.loc[joined["flight"].str.contains("Flight", case=False), "score"].mean()
        gc = joined.loc[joined["flight"].str.contains("Ground", case=False), "score"].mean()

        rows.append({
            "target_factor": target,
            "best_match_by_loading": best_by_load, "loading_corr": load_corrs[best_by_load],
            "best_match_by_score": best_by_score, "score_corr": score_corrs[best_by_score],
            "agree": best_by_load == best_by_score,
            "flight_ground_diff_matched": fl - gc,
        })
    return rows


def leave_one_tissue_out(ref_loadings, ref_scores, labels) -> pd.DataFrame:
    wide, wide_labels = residualize_on_qc()
    mice = wide.index.tolist()
    all_rows = []
    for excluded in PRIMARY_TISSUES_MOFA:
        remaining = [t for t in PRIMARY_TISSUES_MOFA if t != excluded]
        wide_sub = restrict_to_tissues(wide, remaining)
        print(f"\n--- Excluding {excluded}: fitting MOFA+ on {remaining} ---")
        scores_new, loadings_new = fit_mofa_custom_views(wide_sub, mice, remaining, seed=42)
        rows = match_and_test(loadings_new, scores_new, ref_loadings, ref_scores, labels)
        for r in rows:
            r["excluded_tissue"] = excluded
            all_rows.append(r)
            print(f"  {r['target_factor']}: matched {r['best_match_by_score']} "
                  f"(score r={r['score_corr']:.2f}, loading r={r['loading_corr']:.2f}), "
                  f"flight-ground diff={r['flight_ground_diff_matched']:.3f}")
    report = pd.DataFrame(all_rows)
    report.to_csv(OUT_DIR / "experiment36_leave_one_tissue_out.csv", index=False)
    return report


def multi_seed_refits(ref_loadings, ref_scores, labels) -> pd.DataFrame:
    wide, _ = residualize_on_qc()
    mice = wide.index.tolist()
    all_rows = []
    for seed in MULTISEED_SEEDS:
        print(f"\n--- Refitting full 6-tissue MOFA+ with seed={seed} ---")
        scores_new, loadings_new = fit_mofa_on_subset(wide, mice, seed=seed)
        rows = match_and_test(loadings_new, scores_new, ref_loadings, ref_scores, labels)
        for r in rows:
            r["seed"] = seed
            all_rows.append(r)
            print(f"  {r['target_factor']}: matched {r['best_match_by_score']} "
                  f"(score r={r['score_corr']:.2f}, loading r={r['loading_corr']:.2f}), "
                  f"flight-ground diff={r['flight_ground_diff_matched']:.3f}")
    report = pd.DataFrame(all_rows)
    report.to_csv(OUT_DIR / "experiment36_multiseed_refits.csv", index=False)
    return report


def main():
    ref_scores, ref_loadings, labels = load_reference()

    print("=== Part 1: leave-one-tissue-out MOFA+ refits ===")
    loto = leave_one_tissue_out(ref_loadings, ref_scores, labels)

    print("\n=== Part 2: multi-seed MOFA+ refits (full 6-tissue matrix) ===")
    multiseed = multi_seed_refits(ref_loadings, ref_scores, labels)

    print("\n=== Summary: leave-one-tissue-out ===")
    print(loto.groupby("target_factor")[["score_corr", "flight_ground_diff_matched"]].agg(["mean", "min", "max"]))

    print("\n=== Summary: multi-seed ===")
    print(multiseed.groupby("target_factor")[["score_corr", "flight_ground_diff_matched"]].agg(["mean", "min", "max"]))


if __name__ == "__main__":
    main()
