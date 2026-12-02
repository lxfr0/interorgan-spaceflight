"""Discovery Project reframing -- expanded candidate regulator panel to
check whether HIF1A is truly the strongest
regulator once compared against a much larger candidate set. Same
method as Experiment 14 (TRRUST mouse target genes + ssGSEA, a declared
proxy for full DoRothEA/PROGENy/VIPER), extended to 13 regulators
spanning oxygen/metabolism, stress, and immune categories:

Oxygen/metabolism: HIF1A, HIF2A (EPAS1), PGC1A (PPARGC1A), SREBF1,
SREBF2, PPARA, PPARG (now scored individually, not pooled into one
"PPAR" the way Experiment 14 did).
Stress: NRF2 (NFE2L2), ATF4, XBP1.
Immune: STAT1, IRF7, NF-kB (NFKB1+RELA, kept pooled -- it's a single
heterodimeric complex, unlike the individual PPAR isoforms).
Kept from Experiment 14 for continuity: FOXO (FOXO1+FOXO3).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import pandas as pd

from discovery.state_experiment14_regulators import (
    build_regulator_gene_sets,
    correlate_with_factors,
    score_regulators_per_tissue,
)

OUT_DIR = Path("results/state_matrix")

EXPANDED_REGULATOR_TF_GROUPS = {
    "NRF2": ["NFE2L2 mouse"],
    "HIF1A": ["HIF1A mouse"],
    "HIF2A": ["EPAS1 mouse"],
    "PGC1A": ["PPARGC1A mouse"],
    "SREBF1": ["SREBF1 mouse"],
    "SREBF2": ["SREBF2 mouse"],
    "PPARA": ["PPARA mouse"],
    "PPARG": ["PPARG mouse"],
    "FOXO": ["FOXO1 mouse", "FOXO3 mouse"],
    "ATF4": ["ATF4 mouse"],
    "XBP1": ["XBP1 mouse"],
    "STAT1": ["STAT1 mouse"],
    "IRF7": ["IRF7 mouse"],
    "NFkB": ["NFKB1 mouse", "RELA mouse"],
}


def run_expanded_regulator_analysis() -> pd.DataFrame:
    import discovery.state_experiment14_regulators as e14

    e14.REGULATOR_TF_GROUPS = EXPANDED_REGULATOR_TF_GROUPS  # reuse Experiment 14's scoring pipeline with the bigger panel

    regulator_sets = build_regulator_gene_sets()
    regulator_scores = score_regulators_per_tissue(regulator_sets)

    factor_scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    corr_report = correlate_with_factors(regulator_scores, factor_scores)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    regulator_scores.to_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv", index=False)
    corr_report.to_csv(OUT_DIR / "experiment16_expanded_regulator_factor_correlations.csv", index=False)

    # rank regulators by cross-tissue consistency for Factor1: mean |correlation| and how many tissues exceed 0.5
    f1 = corr_report[corr_report["factor"] == "Factor1"].copy()
    f1["abs_corr"] = f1["correlation"].abs()
    summary = f1.groupby("regulator").apply(
        lambda g: pd.Series({
            "mean_abs_corr": g["abs_corr"].mean(),
            "n_tissues_over_0_5": int((g["abs_corr"] > 0.5).sum()),
            "n_tissues": len(g),
        }),
        include_groups=False,
    ).sort_values("mean_abs_corr", ascending=False)
    print("\nFactor1 regulator ranking by cross-tissue consistency:")
    print(summary.round(3))
    summary.to_csv(OUT_DIR / "experiment16_factor1_regulator_ranking.csv")

    print(f"\nWrote expanded regulator results to {OUT_DIR}")
    return corr_report


if __name__ == "__main__":
    run_expanded_regulator_analysis()
