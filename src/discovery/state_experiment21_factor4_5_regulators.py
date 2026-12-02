"""Discovery Project reframing -- regulator correlations for Factor4/5,
reusing the already-scored 13-regulator panel (Experiment 16, no new
ssGSEA scoring needed) rather than re-running it. NRF2 (NFE2L2) is the
natural expected positive control here, since the genotype itself is an
Nrf2 knockout -- if the pipeline and factor interpretation are sound,
NRF2 target-gene activity should track these two genotype-associated
factors more than it tracked the flight-associated Factor1/2.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/state_matrix")


def run_factor4_5_regulators() -> pd.DataFrame:
    regulator_scores = pd.read_csv("results/state_matrix/experiment16_expanded_regulator_scores.csv")
    factor_scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)

    wide = regulator_scores.pivot_table(index="mouse", columns=["tissue", "regulator"], values="score_z")
    wide.columns = [f"{t}::{r}" for t, r in wide.columns]

    rows = []
    for factor in ["Factor4", "Factor5"]:
        for col in wide.columns:
            common = wide[col].dropna().index.intersection(factor_scores.index)
            corr = wide.loc[common, col].corr(factor_scores.loc[common, factor])
            tissue, regulator = col.split("::")
            rows.append({"factor": factor, "tissue": tissue, "regulator": regulator, "correlation": corr})

    report = pd.DataFrame(rows)
    report["abs_corr"] = report["correlation"].abs()

    for factor in ["Factor4", "Factor5"]:
        sub = report[report["factor"] == factor]
        print(f"\n{factor} top regulator-tissue correlations:")
        print(sub.sort_values("abs_corr", ascending=False).head(10)[["tissue", "regulator", "correlation"]].to_string(index=False))

        nrf2_rows = sub[sub["regulator"] == "NRF2"]
        print(f"\n{factor} NRF2 correlations specifically (expected positive control):")
        print(nrf2_rows[["tissue", "correlation"]].to_string(index=False))

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.drop(columns="abs_corr").to_csv(OUT_DIR / "experiment21_factor4_5_regulator_correlations.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment21_factor4_5_regulator_correlations.csv'}")
    return report


if __name__ == "__main__":
    run_factor4_5_regulators()
