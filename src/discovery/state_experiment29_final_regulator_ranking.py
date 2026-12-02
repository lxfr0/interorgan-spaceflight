"""Discovery Project reframing -- final Phase 2 regulator ranking:
merges the original 13-regulator panel (Experiment 16) with the 5 newly
scored ones (Experiment 27: LXR, IRF1, STAT2, IRF9, CEBPB) into one
18-regulator panel matching the user's full requested list, correlated
against both Factor1 and Factor2.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/state_matrix")

FACTOR1_CATEGORIES = {
    "metabolic": ["SREBF1", "SREBF2", "LXR", "PPARA", "PPARG", "FOXO"],
    "stress": ["NRF2", "HIF1A", "ATF4"],
    "immune": ["STAT1", "IRF1", "IRF7", "NFkB"],
}
FACTOR2_CATEGORIES = {
    "interferon": ["STAT1", "STAT2", "IRF7", "IRF9"],
    "adipose_inflammation": ["NFkB", "CEBPB", "PPARG"],
}


def merge_and_correlate() -> pd.DataFrame:
    old_scores = pd.read_csv("results/state_matrix/experiment16_expanded_regulator_scores.csv")
    new_scores = pd.read_csv("results/state_matrix/experiment27_new_regulator_scores.csv")
    all_scores = pd.concat([old_scores, new_scores], ignore_index=True)

    factor_scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    wide = all_scores.pivot_table(index="mouse", columns=["tissue", "regulator"], values="score_z")
    wide.columns = [f"{t}::{r}" for t, r in wide.columns]

    rows = []
    for factor in ["Factor1", "Factor2"]:
        for col in wide.columns:
            common = wide[col].dropna().index.intersection(factor_scores.index)
            corr = wide.loc[common, col].corr(factor_scores.loc[common, factor])
            tissue, regulator = col.split("::")
            rows.append({"factor": factor, "tissue": tissue, "regulator": regulator, "correlation": corr})

    report = pd.DataFrame(rows)
    report["abs_corr"] = report["correlation"].abs()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.drop(columns="abs_corr").to_csv(OUT_DIR / "experiment29_final_regulator_correlations.csv", index=False)

    for factor, categories in [("Factor1", FACTOR1_CATEGORIES), ("Factor2", FACTOR2_CATEGORIES)]:
        print(f"\n=== {factor} regulator ranking (requested panel only) ===")
        f = report[report["factor"] == factor]
        for category, regulators in categories.items():
            sub = f[f["regulator"].isin(regulators)]
            summary = sub.groupby("regulator")["abs_corr"].mean().sort_values(ascending=False) if "abs_corr" in sub else \
                sub.assign(abs_corr=sub["correlation"].abs()).groupby("regulator")["abs_corr"].mean().sort_values(ascending=False)
            print(f"\n  {category}:")
            for reg, val in summary.items():
                n_missing = len(regulators) - sub["regulator"].nunique() if reg == summary.index[0] else None
                print(f"    {reg}: mean|r| across tissues = {val:.3f}")
            missing = set(regulators) - set(sub["regulator"].unique())
            if missing:
                print(f"    (not found/scored: {missing})")

    print(f"\nWrote {OUT_DIR / 'experiment29_final_regulator_correlations.csv'}")
    return report


if __name__ == "__main__":
    merge_and_correlate()
