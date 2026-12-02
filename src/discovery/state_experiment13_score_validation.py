"""Discovery Project reframing -- full validation of the Adaptation
State Score (Factor1): true leave-one-mouse-out (refit MOFA+ 24 times,
not just resampling already-fit scores) and predictability (does the
score alone classify flight vs ground?).

LOMO here means what it means everywhere else in this project: refit
the whole model excluding one mouse, not just drop a row from
already-computed scores. The complication specific to factor models is
identifiability -- a fresh MOFA+ fit on 23 mice has no guarantee its
"Factor1" is oriented (or even ordered) the same way as the original
fit's Factor1. Resolved by matching: correlate each new fit's factor
loadings against the original Factor1 loadings (same feature columns,
so directly comparable) and take the best-|correlation| match, flipping
sign if the correlation is negative, before testing whether the
flight-ground separation survives in the 23 remaining mice.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut, cross_val_predict

from discovery.state_experiment6_qc_residualization import residualize_on_qc
from discovery.state_experiment8_mofa import N_FACTORS, build_views

OUT_DIR = Path("results/state_matrix")


def fit_mofa_on_subset(wide: pd.DataFrame, mice: list[str], seed: int = 42):
    """Runs a fresh MOFA+ fit on exactly these mice, returns (scores, loadings)."""
    from mofapy2.run.entry_point import entry_point

    sub = wide.loc[mice]
    data, view_names, sample_names, feature_names_by_view = build_views(sub)

    ep = entry_point()
    ep.set_data_options(scale_views=True, center_groups=True)
    ep.set_data_matrix(
        data, views_names=view_names, groups_names=["all_mice"],
        samples_names=[sample_names], features_names=[feature_names_by_view[v] for v in view_names],
    )
    ep.set_model_options(factors=N_FACTORS, ard_weights=True, spikeslab_weights=True)
    # verbose=True triggers a ZeroDivisionError inside mofapy2's internal timing
    # code on some small/fast-converging fits (verified: happened on the 23-mouse
    # LOMO refits but not the 24-mouse full fit) -- keep it False like the main fit.
    ep.set_train_options(iter=1000, convergence_mode="fast", seed=seed, quiet=True, verbose=False)
    ep.build()
    ep.run()

    tmp_file = OUT_DIR / "_mofa_lomo_tmp.hdf5"
    ep.save(outfile=str(tmp_file), save_data=False)

    import h5py

    with h5py.File(tmp_file, "r") as f:
        z = f["expectations"]["Z"]["all_mice"][()].T
        sample_out = [s.decode() if isinstance(s, bytes) else s for s in f["samples"]["all_mice"][()]]
        view_names_out = [v.decode() if isinstance(v, bytes) else v for v in f["views"]["views"][()]]
        weights, feat_names = {}, {}
        for view in view_names_out:
            weights[view] = f["expectations"]["W"][view][()].T
            feat_names[view] = [ff.decode() if isinstance(ff, bytes) else ff for ff in f["features"][view][()]]
    tmp_file.unlink(missing_ok=True)

    n_factors = z.shape[1]
    factor_cols = [f"Factor{i+1}" for i in range(n_factors)]
    scores = pd.DataFrame(z, index=sample_out, columns=factor_cols)
    all_loadings = []
    for view in view_names_out:
        w = pd.DataFrame(weights[view], index=feat_names[view], columns=factor_cols)
        all_loadings.append(w)
    loadings = pd.concat(all_loadings)
    return scores, loadings


def match_factor(new_loadings: pd.DataFrame, reference_loadings: pd.Series) -> tuple[str, float]:
    common = new_loadings.index.intersection(reference_loadings.index)
    corrs = new_loadings.loc[common].corrwith(reference_loadings.loc[common])
    best = corrs.abs().idxmax()
    return best, corrs[best]


def run_lomo_validation(seed: int = 0) -> dict:
    print("Fitting the full-data reference MOFA+ model...")
    from discovery.state_experiment8_mofa import run_mofa as run_mofa_full

    full = run_mofa_full()
    ref_scores, ref_loadings, labels = full["scores"], full["loadings"], full["labels"]
    ref_f1_loadings = ref_loadings["Factor1"]

    wide, _ = residualize_on_qc()
    mice = wide.index.tolist()

    diffs = []
    match_quality = []
    for held_out in mice:
        train_mice = [m for m in mice if m != held_out]
        scores_sub, loadings_sub = fit_mofa_on_subset(wide, train_mice, seed=seed)
        matched_factor, corr = match_factor(loadings_sub, ref_f1_loadings)
        sign = 1 if corr >= 0 else -1
        matched_scores = sign * scores_sub[matched_factor]

        joined = matched_scores.to_frame("score").join(labels.loc[train_mice])
        fl = joined.loc[joined["flight"].str.contains("Flight", case=False), "score"].mean()
        gc = joined.loc[joined["flight"].str.contains("Ground", case=False), "score"].mean()
        diffs.append(fl - gc)
        match_quality.append(abs(corr))
        print(f"  held out {held_out}: matched {matched_factor} (|r|={abs(corr):.2f}), flight-ground diff={fl - gc:.3f}")

    from common.validation import stability_fraction

    stability = stability_fraction(diffs)
    print(f"\nLOMO (true refit + factor-matching) direction-stability: {stability:.3f}")
    print(f"Mean |match correlation| to original Factor1: {np.mean(match_quality):.3f}")

    pd.DataFrame({"held_out_mouse": mice, "flight_ground_diff": diffs, "match_quality": match_quality}).to_csv(
        OUT_DIR / "experiment13_lomo_refit_results.csv", index=False
    )

    print("\nTesting predictability: does the Adaptation State Score alone classify flight vs ground?")
    adaptation_score = pd.read_csv(OUT_DIR / "experiment9_adaptation_state_score.csv", index_col=0)
    x = adaptation_score[["adaptation_state_score"]].values
    y = (adaptation_score["flight"].str.contains("Flight", case=False)).astype(int).values

    loo = LeaveOneOut()
    preds = cross_val_predict(LogisticRegression(), x, y, cv=loo)
    accuracy = float((preds == y).mean())

    probs = cross_val_predict(LogisticRegression(), x, y, cv=loo, method="predict_proba")[:, 1]
    from sklearn.metrics import roc_auc_score

    auc = roc_auc_score(y, probs)
    print(f"Leave-one-mouse-out classification accuracy: {accuracy:.3f}, AUC: {auc:.3f}")

    pd.Series({"lomo_accuracy": accuracy, "lomo_auc": auc, "lomo_refit_stability": stability}).to_csv(
        OUT_DIR / "experiment13_score_validation_summary.csv"
    )
    print(f"\nWrote validation summary to {OUT_DIR}")
    return {"lomo_refit_stability": stability, "lomo_accuracy": accuracy, "lomo_auc": auc}


if __name__ == "__main__":
    run_lomo_validation()
