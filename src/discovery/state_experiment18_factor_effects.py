"""Discovery Project reframing -- formal, permutation-based tests of
flight main effect, genotype main effect, and genotype x flight
interaction for every MOFA factor (Factor1 already established via
Experiment 9/12's flight-only permutation test; this generalizes to all
three effects and applies it to Factor2 and Factor3 too, per explicit
instruction to determine Factor3's status before moving on).

Three separate permutation schemes, each targeting only the effect under
test rather than conflating all three:
- Flight main effect: permute flight within genotype (unchanged from
  every other flight test in this project).
- Genotype main effect: permute genotype within flight (the symmetric
  counterpart).
- Genotype x flight interaction: Freedman-Lane residual permutation --
  fit the main-effects-only reduced model, permute its residuals while
  holding the reduced model's fitted values and the original
  genotype/flight design fixed, refit the full interaction model on the
  reconstructed response, and compare the interaction coefficient's
  magnitude to this null. A naive full-relabeling permutation of the
  joint (genotype, flight) assignment was used in an earlier version of
  this analysis; it was replaced because it destroys both main effects
  in the null distribution, testing a compound null rather than
  isolating the interaction.
"""

__author__ = "Alexander Rahman"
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
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    return observed, (b + 1) / (N_PERMUTATIONS + 1)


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
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    return observed, (b + 1) / (N_PERMUTATIONS + 1)


def test_interaction(values: pd.Series, labels: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float]:
    """Freedman-Lane permutation test for the genotype x flight interaction.

    A naive full-relabeling permutation (shuffling the joint genotype/flight
    assignment across all 24 mice) destroys both main effects in the null
    distribution, not just the interaction -- it tests a compound null
    ("no genotype effect, no flight effect, and no interaction") rather than
    the intended null ("no interaction, given whatever main effects exist").
    Freedman-Lane instead: (1) fits the reduced, main-effects-only model; (2)
    permutes its residuals while keeping the reduced model's fitted values and
    the original genotype/flight design fixed; (3) refits the full
    interaction model on the reconstructed response and reads off the
    interaction coefficient. This isolates the interaction term under a null
    that leaves the main effects intact.
    """
    data = values.rename("v").to_frame().join(labels)
    reduced = smf.ols("v ~ C(genotype) + C(flight)", data=data).fit()
    full = smf.ols("v ~ C(genotype) * C(flight)", data=data).fit()
    interaction_terms = [c for c in full.params.index if ":" in c]
    observed = full.params[interaction_terms[0]]

    fitted_reduced = reduced.fittedvalues.values
    resid_reduced = reduced.resid.values
    null = []
    for _ in range(N_PERMUTATIONS):
        perm_resid = rng.permutation(resid_reduced)
        perm_data = data.copy()
        perm_data["v"] = fitted_reduced + perm_resid
        m = smf.ols("v ~ C(genotype) * C(flight)", data=perm_data).fit()
        null.append(m.params[[c for c in m.params.index if ":" in c][0]])
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    return observed, (b + 1) / (N_PERMUTATIONS + 1)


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
