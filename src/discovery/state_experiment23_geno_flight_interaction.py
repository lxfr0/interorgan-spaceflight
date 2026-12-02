"""Nrf2 x flight interaction round -- Analysis 1: formal
FactorScore ~ Genotype + Flight + Genotype:Flight for Factor1/2/4/5,
with full effect sizes and 95% CIs (parametric OLS), reported alongside
the permutation p-values already computed in Experiment 18 (the more
robust significance test at n=24, kept as the primary call; the
parametric CIs here are for effect-size reporting, not as a
replacement significance test).
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf

OUT_DIR = Path("results/state_matrix")
FACTORS = ["Factor1", "Factor2", "Factor4", "Factor5"]


def run_interaction_models() -> pd.DataFrame:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    perm_battery = pd.read_csv("results/state_matrix/experiment18_factor_effects_battery.csv").set_index("factor")

    rows = []
    for factor in FACTORS:
        model = smf.ols(f"{factor} ~ C(genotype) * C(flight)", data=scores).fit()
        ci = model.conf_int(alpha=0.05)

        for term, label in [
            ("C(genotype)[T.Wild Type]", "genotype (WT vs Nrf2KO)"),
            ("C(flight)[T.Space Flight]", "flight (Space Flight vs Ground)"),
            ("C(genotype)[T.Wild Type]:C(flight)[T.Space Flight]", "genotype:flight interaction"),
        ]:
            perm_col = {"genotype (WT vs Nrf2KO)": "genotype_p", "flight (Space Flight vs Ground)": "flight_p",
                        "genotype:flight interaction": "interaction_p"}[label]
            rows.append({
                "factor": factor,
                "term": label,
                "effect": model.params[term],
                "ci_lo": ci.loc[term, 0],
                "ci_hi": ci.loc[term, 1],
                "ols_p": model.pvalues[term],
                "permutation_p": perm_battery.loc[factor, perm_col],
            })
        print(f"\n{factor} (R^2={model.rsquared:.3f}):")
        for r in rows[-3:]:
            print(f"  {r['term']}: effect={r['effect']:.3f} [{r['ci_lo']:.3f}, {r['ci_hi']:.3f}], "
                  f"OLS p={r['ols_p']:.4f}, permutation p={r['permutation_p']:.4f}")

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment23_factor_interaction_effects.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment23_factor_interaction_effects.csv'}")
    return report


if __name__ == "__main__":
    run_interaction_models()
