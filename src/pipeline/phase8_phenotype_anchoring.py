"""Phase 8: physiological anchoring. See PROJECT_PROTOCOL.md "Phase 8".

NOT YET RUNNABLE: needs a small, prespecified phenotype table (CBC,
red-cell indices, platelets, coagulation/fibrinolysis, body/organ
weight, plasma metabolites) for the same 24 MHU3_FL/GC mice, with exact
animal-level linkage verified first. OSD-690 (bone marrow, same MHU-3
mission) is the candidate source per PROJECT_PROTOCOL.md, but its RNA-seq
deposit itself does not carry phenotype tables -- those live in the
source publication's supplementary materials (Shimizu et al., Commun
Biol 2023) if anywhere. Nothing is fabricated here; this module documents
the primary test and the systemic-vs-local comparison it will run, and
refuses to execute without real phenotype data.

Primary test, once data exists:
    phenotype ~ genotype + flight + genotype:flight + systemic_score
Then a nested (mouse-level) cross-validated comparison of predictive
performance: (1) the Phase 4 dysregulation score / Phase 7 factor vs.
(2) the single best-performing tissue-program score vs. (3) genotype and
flight alone. Framed as association/prediction, never causality.
"""

__author__ = "Alexander Rahman"
import pandas as pd
import statsmodels.formula.api as smf
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import LeaveOneOut, cross_val_score


def anchor_test(phenotype: pd.Series, predictors: pd.DataFrame, systemic_col: str) -> dict:
    data = predictors.join(phenotype.rename("phenotype"), how="inner")
    model = smf.ols(f"phenotype ~ C(genotype) * C(flight) + {systemic_col}", data=data).fit()
    return {"coef": model.params.get(systemic_col, float("nan")), "p": model.pvalues.get(systemic_col, float("nan")), "n": len(data)}


def systemic_vs_local_comparison(phenotype: pd.Series, systemic_score: pd.Series, best_local_score: pd.Series, genotype_flight_only: pd.DataFrame) -> dict:
    """Nested (leave-one-mouse-out) R^2 comparison. All three inputs must
    share the same mouse index as phenotype."""
    loo = LeaveOneOut()
    results = {}
    for name, X in [
        ("systemic_score", systemic_score.to_frame()),
        ("best_local_score", best_local_score.to_frame()),
        ("genotype_flight_only", genotype_flight_only),
    ]:
        common = X.index.intersection(phenotype.index)
        scores = cross_val_score(LinearRegression(), X.loc[common], phenotype.loc[common], cv=loo, scoring="r2")
        results[name] = scores.mean()
    return results


if __name__ == "__main__":
    raise SystemExit(
        "Phase 8 needs a prespecified, animal-linked phenotype table first -- "
        "see this module's docstring. Not runnable yet."
    )
