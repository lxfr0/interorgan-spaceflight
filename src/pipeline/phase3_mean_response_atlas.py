"""Phase 3: the ordinary (baseline, non-headline) tissue response atlas.
See PROJECT_PROTOCOL.md "Phase 3" -- this exists so Phase 4-6's
coordination results can be checked against whether they occur *despite*
or *alongside* only modest mean-level pathway change, not to itself be
the headline.

Two model shapes, because the confirmatory node set has two different
repeated-measures structures (PROJECT_PROTOCOL.md Phase 2):
- Secondary-atlas programs and the 6 pooled axis-4 (stress-repair) nodes
  are scored in multiple tissues per mouse, so they get the full
  repeated-measures model:
      score ~ genotype * flight * tissue + (1 | mouse)
- Axis 1-3 confirmatory nodes are each defined in exactly one tissue by
  design (e.g. "liver acute-phase response" has no cross-tissue repeats),
  so there is nothing for a tissue term or a mouse random effect to do --
  these get an ordinary `score ~ genotype * flight` per node instead.

Uses the "mean" (ssGSEA) score as primary; the "rank" score from the same
Phase 2 output can be substituted to sanity-check that a result isn't an
artifact of one scoring method (PROJECT_PROTOCOL.md's score-method
concordance requirement).
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats as sstats
from statsmodels.stats.multitest import multipletests

CONFIRMATORY_PATH = Path("results/pathway_scores/confirmatory_matrix.csv")
SECONDARY_PATH = Path("results/pathway_scores/secondary_matrix.csv")
OUT_DIR = Path("results/mean_response")


def _lrt(data: pd.DataFrame, full_formula: str, reduced_formula: str) -> float:
    full = smf.mixedlm(full_formula, data, groups=data["mouse"]).fit(reml=False)
    reduced = smf.mixedlm(reduced_formula, data, groups=data["mouse"]).fit(reml=False)
    df_diff = full.df_modelwc - reduced.df_modelwc
    if df_diff <= 0:
        raise ValueError(f"Non-nested comparison (df_diff={df_diff}): '{full_formula}' vs '{reduced_formula}'")
    return sstats.chi2.sf(2 * (full.llf - reduced.llf), df_diff)


def fit_repeated_measures(data: pd.DataFrame) -> dict:
    """data: one program's rows, columns mouse/genotype/flight/tissue/score.

    LRT term tests must respect marginality -- comparing two formulas that
    both contain a higher-order interaction covering the term under test
    (e.g. testing flight:tissue while genotype:flight:tissue is still in
    both models) gives an identical column space and a spurious df_diff=0,
    not a real test (verified against this data: k_fe was 32 in both
    "full" and "reduced" formulas when only the 2-way term was dropped
    with the 3-way still present). So each term is tested against the
    appropriate reference model with any higher-order term already
    removed, not against the single top-level 3-way model:
      - flight:tissue and genotype:flight -- tested within the all-2-way,
        no-3-way reference model.
      - flight main effect -- tested within a purely additive
        (genotype+flight+tissue) reference model, since testing a main
        effect while any interaction involving it remains would have the
        same marginality problem.
    This makes Phase 3 explicitly a baseline/context atlas (as
    PROJECT_PROTOCOL.md already says it is), not a full Type-III ANOVA.
    """
    two_way_formula = "score ~ C(genotype) + C(flight) + C(tissue) + C(genotype):C(flight) + C(genotype):C(tissue) + C(flight):C(tissue)"
    additive_formula = "score ~ C(genotype) + C(flight) + C(tissue)"

    result = {
        "p_flight_tissue": _lrt(data, two_way_formula, two_way_formula.replace(" + C(flight):C(tissue)", "")),
        "p_genotype_flight": _lrt(data, two_way_formula, two_way_formula.replace(" + C(genotype):C(flight)", "")),
        "p_flight": _lrt(data, additive_formula, additive_formula.replace(" + C(flight)", "")),
    }
    result["flight_effect_size"] = data.groupby("flight")["score"].mean().diff().abs().max()
    return result


def fit_single_tissue(data: pd.DataFrame) -> dict:
    """data: one confirmatory axis1-3 node's rows, one score per mouse, no tissue repeats."""
    model = smf.ols("score ~ C(genotype) * C(flight)", data=data).fit()
    return {
        "p_flight": model.pvalues.get("C(flight)[T.Space Flight]", np.nan),
        "p_genotype_flight": model.pvalues.get("C(genotype)[T.Wild Type]:C(flight)[T.Space Flight]", np.nan),
        "p_flight_tissue": np.nan,  # no tissue factor for single-tissue nodes
        "flight_effect_size": data.groupby("flight")["score"].mean().diff().abs().max(),
    }


def run_phase3(method: str = "mean") -> pd.DataFrame:
    confirmatory = pd.read_csv(CONFIRMATORY_PATH)
    secondary = pd.read_csv(SECONDARY_PATH)
    confirmatory = confirmatory[confirmatory["method"] == method]
    secondary = secondary[secondary["method"] == method]

    rows = []
    # multi-tissue: pooled axis-4 nodes + secondary atlas
    multi_tissue = pd.concat(
        [confirmatory[confirmatory["tissue"] != "pooled_primary_6"], secondary], ignore_index=True
    )
    # axis 1-3 nodes are single-tissue by construction; axis-4 (pre-pool, per-tissue rows)
    # already included above via the multi-tissue slice, so fit them with the repeated-
    # measures model like the secondary atlas.
    axis123_names = set(confirmatory.loc[confirmatory.groupby("program")["tissue"].transform("nunique") == 1, "program"])

    for program, sub in confirmatory.groupby("program"):
        if program in axis123_names:
            try:
                fit = fit_single_tissue(sub)
            except Exception as exc:  # noqa: BLE001
                print(f"  {program}: single-tissue fit failed ({exc})")
                continue
        else:
            try:
                fit = fit_repeated_measures(sub)
            except Exception as exc:  # noqa: BLE001
                print(f"  {program}: repeated-measures fit failed ({exc})")
                continue
        fit["program"] = program
        fit["feature_set"] = "confirmatory"
        rows.append(fit)
        print(f"  fit confirmatory::{program}")

    for program, sub in secondary.groupby("program"):
        try:
            fit = fit_repeated_measures(sub)
        except Exception as exc:  # noqa: BLE001
            print(f"  {program}: repeated-measures fit failed ({exc})")
            continue
        fit["program"] = program
        fit["feature_set"] = "secondary"
        rows.append(fit)
        print(f"  fit secondary::{program}")

    atlas = pd.DataFrame(rows)
    for label in ["flight", "genotype_flight", "flight_tissue"]:
        valid = atlas[f"p_{label}"].notna()
        if valid.sum() > 0:
            atlas.loc[valid, f"q_{label}"] = multipletests(atlas.loc[valid, f"p_{label}"], method="fdr_bh")[1]
        else:
            atlas[f"q_{label}"] = np.nan

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    atlas.to_csv(OUT_DIR / f"phase3_mean_response_atlas_{method}.csv", index=False)
    print(f"\nWrote {OUT_DIR / f'phase3_mean_response_atlas_{method}.csv'}")
    print(f"Programs with q_flight<0.05: {(atlas['q_flight'] < 0.05).sum()} / {atlas['q_flight'].notna().sum()}")
    return atlas


if __name__ == "__main__":
    run_phase3()
