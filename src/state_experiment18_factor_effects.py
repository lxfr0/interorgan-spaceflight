"""Discovery Project reframing -- formal, permutation-based tests of
flight main effect, genotype main effect, and genotype x flight
interaction for every MOFA factor (Factor1 already established via
Experiment 9/12's flight-only permutation test; this generalizes to all
three effects and applies it to Factor2 and Factor3 too, per explicit
instruction to determine Factor3's status before moving on).

Three separate permutation schemes, each permuting only the labels
relevant to the effect under test (never the whole label set at once,
which would conflate effects):
- Flight main effect: permute flight within genotype (unchanged from
  every other flight test in this project).
- Genotype main effect: permute genotype within flight (the symmetric
  counterpart).
- Genotype x flight interaction: permute the full (genotype, flight)
  cell assignment across all 24 mice (preserving the 6/6/6/6 cell
  sizes), refit, and compare the OLS interaction coefficient's
  magnitude to this null -- tests whether the observed interaction is
  more extreme than random reassignment of animals to the four cells.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

OUT_DIR = Path("results/state_matrix")
N_PERMUTATIONS = 2000


def load_scores_and_labels() -> tuple[pd.DataFrame, pd.DataFrame]:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    labels = scores[["genotype", "flight"]]
    factor_cols = [c for c in scores.columns if c.startswith("Factor")]
    return scores[factor_cols], labels


def test_flight_main_effect(values: pd.Series, labels: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float]:
    joined = values.rename("v").to_frame().join(labels)
    observed = (
        joined.loc[joined["flight"].str.contains("Flight", case=False), "v"].mean()
        - joined.loc[joined["flight"].str.contains("Ground", case=False), "v"].mean()
    )
    null = []
    for _ in range(N_PERMUTATIONS):
        perm = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            perm.loc[idx, "flight"] = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
        j = values.rename("v").to_frame().join(perm)
        null.append(
            j.loc[j["flight"].str.contains("Flight", case=False), "v"].mean()
            - j.loc[j["flight"].str.contains("Ground", case=False), "v"].mean()
        )
    return observed, float(np.mean(np.abs(null) >= abs(observed)))


def test_genotype_main_effect(values: pd.Series, labels: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float]:
    joined = values.rename("v").to_frame().join(labels)
    observed = (
        joined.loc[joined["genotype"] == "Wild Type", "v"].mean() - joined.loc[joined["genotype"] == "Nrf2KO", "v"].mean()
    )
    null = []
    for _ in range(N_PERMUTATIONS):
        perm = labels.copy()
        for flight, idx in labels.groupby("flight").groups.items():
            perm.loc[idx, "genotype"] = labels.loc[idx, "genotype"].sample(frac=1, random_state=rng.integers(1 << 31)).values
        j = values.rename("v").to_frame().join(perm)
        null.append(j.loc[j["genotype"] == "Wild Type", "v"].mean() - j.loc[j["genotype"] == "Nrf2KO", "v"].mean())
    return observed, float(np.mean(np.abs(null) >= abs(observed)))


def test_interaction(values: pd.Series, labels: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float]:
    data = values.rename("v").to_frame().join(labels)
    model = smf.ols("v ~ C(genotype) * C(flight)", data=data).fit()
    interaction_terms = [c for c in model.params.index if ":" in c]
    observed = model.params[interaction_terms[0]]

    null = []
    mice = data.index.tolist()
    for _ in range(N_PERMUTATIONS):
        shuffled_idx = rng.permutation(mice)
        perm_data = data.copy()
        perm_data[["genotype", "flight"]] = labels.loc[shuffled_idx].values
        m = smf.ols("v ~ C(genotype) * C(flight)", data=perm_data).fit()
        null.append(m.params[[c for c in m.params.index if ":" in c][0]])
    return observed, float(np.mean(np.abs(null) >= abs(observed)))


def run_factor_effects_battery(seed: int = 0) -> pd.DataFrame:
    factor_scores, labels = load_scores_and_labels()
    rng = np.random.default_rng(seed)

    rows = []
    for factor in factor_scores.columns:
        values = factor_scores[factor]
        flight_obs, flight_p = test_flight_main_effect(values, labels, rng)
        geno_obs, geno_p = test_genotype_main_effect(values, labels, rng)
        inter_obs, inter_p = test_interaction(values, labels, rng)
        rows.append({
            "factor": factor,
            "flight_effect": flight_obs, "flight_p": flight_p,
            "genotype_effect": geno_obs, "genotype_p": geno_p,
            "interaction_effect": inter_obs, "interaction_p": inter_p,
        })
        print(f"{factor}: flight p={flight_p:.4f} (diff={flight_obs:.3f}), "
              f"genotype p={geno_p:.4f} (diff={geno_obs:.3f}), "
              f"interaction p={inter_p:.4f} (diff={inter_obs:.3f})")

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment18_factor_effects_battery.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment18_factor_effects_battery.csv'}")
    return report


if __name__ == "__main__":
    run_factor_effects_battery()
