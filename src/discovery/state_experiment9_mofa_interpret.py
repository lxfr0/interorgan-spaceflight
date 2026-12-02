"""Discovery Project reframing -- interpret the MOFA+ factors (Experiment
8): which factor separates flight vs ground, what biology it loads on,
and the resulting "Adaptation State Score" (Phase 5's recommended
analyses 1-3, combined since they're one continuous analysis).

"Pathway enrichment on factor loadings" (recommended analysis 2) is
done via each program's own frozen category label
(config/secondary_atlas.json's 16 families -- mitochondrial respiration,
glycolysis, inflammatory signaling, etc.) rather than a fresh GSEA run:
these features are already pathway-level, not genes, so re-running
enrichment on them would be circular. Summing squared loadings by
category per factor gives the same interpretive answer (which biological
domain each factor represents) without that circularity.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import numpy as np
import pandas as pd

from discovery.state_experiment8_mofa import run_mofa
from common.validation import bootstrap_mice, stability_fraction

OUT_DIR = Path("results/state_matrix")
SECONDARY_ATLAS_CONFIG = Path("config/secondary_atlas.json")
N_PERMUTATIONS = 2000
N_BOOTSTRAPS = 1000


def program_category_lookup() -> dict[str, str]:
    programs = json.loads(SECONDARY_ATLAS_CONFIG.read_text())
    return {name: info["category"] for name, info in programs.items()}


def factor_flight_test(scores: pd.DataFrame, labels: pd.DataFrame, factor: str, rng: np.random.Generator) -> tuple[float, float]:
    joined = scores[[factor]].join(labels)
    fl = joined.loc[joined["flight"].str.contains("Flight", case=False), factor].mean()
    gc = joined.loc[joined["flight"].str.contains("Ground", case=False), factor].mean()
    observed = fl - gc

    null = []
    for _ in range(N_PERMUTATIONS):
        perm = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm.loc[idx, "flight"] = shuffled
        j = scores[[factor]].join(perm)
        f = j.loc[j["flight"].str.contains("Flight", case=False), factor].mean()
        g = j.loc[j["flight"].str.contains("Ground", case=False), factor].mean()
        null.append(f - g)
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    p = (b + 1) / (N_PERMUTATIONS + 1)
    return observed, p


def factor_category_composition(loadings: pd.DataFrame, factor: str, category_lookup: dict[str, str]) -> pd.Series:
    sub = loadings[[factor, "tissue"]].copy()
    # index is "<tissue>::SEC::<program>" (state_experiment1_matrix prefixes the tissue,
    # phase2_pathway_scores prefixes secondary-atlas programs with "SEC::") -- strip both
    # to get back to secondary_atlas.json's own keys (e.g. "HALLMARK::Apoptosis").
    sub["program"] = [idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index]
    sub["category"] = sub["program"].map(category_lookup)
    unmapped = sub["category"].isna().sum()
    if unmapped:
        print(f"  warning: {unmapped}/{len(sub)} features did not map to a category")
    share = (sub[factor] ** 2).groupby(sub["category"]).sum()
    return (share / share.sum()).sort_values(ascending=False)


def factor_tissue_composition(loadings: pd.DataFrame, factor: str) -> pd.Series:
    share = (loadings[factor] ** 2).groupby(loadings["tissue"]).sum()
    return (share / share.sum()).sort_values(ascending=False)


def run_interpretation(seed: int = 0) -> dict:
    result = run_mofa()
    scores, loadings, labels = result["scores"], result["loadings"], result["labels"]
    category_lookup = program_category_lookup()
    rng = np.random.default_rng(seed)

    print("Testing each MOFA factor for flight-vs-ground separation:")
    factor_tests = []
    for factor in scores.columns:
        observed, p = factor_flight_test(scores, labels, factor, rng)
        factor_tests.append({"factor": factor, "flight_ground_diff": observed, "permutation_p": p})
        print(f"  {factor}: diff={observed:.3f}, p={p:.4f}")

    factor_report = pd.DataFrame(factor_tests).sort_values("permutation_p")
    best_factor = factor_report.iloc[0]["factor"]
    print(f"\nStrongest flight-separating factor: {best_factor}")

    print(f"\n{best_factor} biological composition (variance share by program category):")
    cat_comp = factor_category_composition(loadings, best_factor, category_lookup)
    print(cat_comp.round(3))

    print(f"\n{best_factor} tissue composition (variance share by tissue):")
    tissue_comp = factor_tissue_composition(loadings, best_factor)
    print(tissue_comp.round(3))

    # Adaptation State Score: the best-separating factor, sign-oriented so higher = more flight-like
    joined = scores[[best_factor]].join(labels)
    fl_mean = joined.loc[joined["flight"].str.contains("Flight", case=False), best_factor].mean()
    gc_mean = joined.loc[joined["flight"].str.contains("Ground", case=False), best_factor].mean()
    sign = 1 if fl_mean > gc_mean else -1
    adaptation_score = sign * scores[best_factor]

    boot_diffs = []
    mice = scores.index.tolist()
    for _ in range(N_BOOTSTRAPS):
        sample = bootstrap_mice(mice, rng)
        s = adaptation_score.loc[sample]
        l = labels.loc[sample]
        fl = s[l["flight"].str.contains("Flight", case=False).values].mean()
        gc = s[l["flight"].str.contains("Ground", case=False).values].mean()
        boot_diffs.append(fl - gc)
    boot_stability = stability_fraction(boot_diffs)
    print(f"\nAdaptation State Score bootstrap direction-stability: {boot_stability:.3f}")

    out = pd.DataFrame({"adaptation_state_score": adaptation_score}).join(labels)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_DIR / "experiment9_adaptation_state_score.csv")
    factor_report.to_csv(OUT_DIR / "experiment9_factor_flight_tests.csv", index=False)
    cat_comp.to_csv(OUT_DIR / "experiment9_best_factor_category_composition.csv", header=["variance_share"])
    tissue_comp.to_csv(OUT_DIR / "experiment9_best_factor_tissue_composition.csv", header=["variance_share"])

    print(f"\nWrote adaptation state score, factor tests, and composition tables to {OUT_DIR}")
    return {
        "factor_report": factor_report,
        "best_factor": best_factor,
        "category_composition": cat_comp,
        "tissue_composition": tissue_comp,
        "adaptation_score_bootstrap_stability": boot_stability,
    }


if __name__ == "__main__":
    run_interpretation()
