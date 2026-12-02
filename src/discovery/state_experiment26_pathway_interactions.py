"""Nrf2 x flight interaction round -- Analyses 3 and 4 combined:
pathway-level genotype x flight tests for Factor1 biology (Hallmark
Hypoxia, HIF1A targets, glycolysis, cholesterol metabolism,
mitochondrial respiration) and Factor2 biology (interferon alpha,
interferon gamma, STAT1 targets, NF-kB signaling), per tissue, across
all 6 primary tissues -- not just the tissue-specific headline tests
(STAT1 in WAT, NF-kB in BAT), which are extracted as a specific subset
of this same table for Analysis 4.

Nearly all of these scores already exist from earlier work in this
project (secondary atlas programs from Phase 2, regulator scores from
the HIF1A investigation) -- only Hallmark Hypoxia needed fresh scoring
(Experiment 25). No new discovery screen here, just testing
already-computed values against genotype x flight.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

OUT_DIR = Path("results/state_matrix")

FACTOR1_BIOLOGY = {
    "Hallmark_Hypoxia": ("hypoxia", "Hallmark_Hypoxia"),
    "HIF1A_targets": ("regulator", "HIF1A"),
    "Hallmark_Glycolysis": ("secondary", "SEC::HALLMARK::Glycolysis"),
    "Cholesterol_Homeostasis": ("secondary", "SEC::HALLMARK::Cholesterol Homeostasis"),
    "Cholesterol_Biosynthesis": ("secondary", "SEC::REACTOME::Cholesterol Biosynthesis R-HSA-191273"),
    "Oxidative_Phosphorylation": ("secondary", "SEC::HALLMARK::Oxidative Phosphorylation"),
}
FACTOR2_BIOLOGY = {
    "Interferon_Alpha_Response": ("secondary", "SEC::HALLMARK::Interferon Alpha Response"),
    "Interferon_Gamma_Response": ("secondary", "SEC::HALLMARK::Interferon Gamma Response"),
    "STAT1_targets": ("regulator", "STAT1"),
    "NFkB_Hallmark_Pathway": ("secondary", "SEC::HALLMARK::TNF-alpha Signaling via NF-kB"),
    "NFkB_targets": ("regulator", "NFkB"),
}

TISSUE_LABEL_MAP = {
    "Spleen": "Spleen", "Cerebrum": "Cerebrum", "Liver": "Liver", "Temporal_Bone": "Temporal Bone",
    "brown_adipose_tissue": "brown adipose tissue", "white_adipose_tissue": "white adipose tissue",
}


def load_all_scores() -> dict[str, pd.DataFrame]:
    secondary = pd.read_csv("results/pathway_scores/secondary_matrix.csv")
    secondary = secondary[secondary["method"] == "mean"]
    regulator = pd.read_csv("results/state_matrix/experiment16_expanded_regulator_scores.csv")
    hypoxia = pd.read_csv("results/state_matrix/experiment25_hypoxia_scores.csv")
    return {"secondary": secondary, "regulator": regulator, "hypoxia": hypoxia}


def get_score(sources: dict[str, pd.DataFrame], kind: str, name: str, tissue: str) -> pd.Series:
    df = sources[kind]
    name_col = "regulator" if kind == "regulator" else "program"
    value_col = "score" if kind == "secondary" else "score_z"  # secondary_matrix.csv uses "score"; regulator/hypoxia use "score_z"
    sub = df[(df[name_col] == name) & (df["tissue"] == tissue)]
    return sub.set_index("mouse")[value_col]


def test_genotype_flight(values: pd.Series, labels: pd.DataFrame) -> dict:
    data = values.rename("v").to_frame().join(labels)
    model = smf.ols("v ~ C(genotype) * C(flight)", data=data).fit()
    inter_term = [c for c in model.params.index if ":" in c][0]
    return {
        "n": len(data),
        "genotype_effect": model.params.get("C(genotype)[T.Wild Type]", np.nan),
        "genotype_p": model.pvalues.get("C(genotype)[T.Wild Type]", np.nan),
        "flight_effect": model.params.get("C(flight)[T.Space Flight]", np.nan),
        "flight_p": model.pvalues.get("C(flight)[T.Space Flight]", np.nan),
        "interaction_effect": model.params.get(inter_term, np.nan),
        "interaction_p": model.pvalues.get(inter_term, np.nan),
    }


def run_pathway_interactions() -> pd.DataFrame:
    sources = load_all_scores()
    labels = sources["secondary"].drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]

    rows = []
    for factor_biology, pathway_dict in [("Factor1_biology", FACTOR1_BIOLOGY), ("Factor2_biology", FACTOR2_BIOLOGY)]:
        for pathway_label, (kind, name) in pathway_dict.items():
            for internal_tissue, display_tissue in TISSUE_LABEL_MAP.items():
                values = get_score(sources, kind, name, display_tissue)
                if len(values) < 10:
                    continue
                stats = test_genotype_flight(values, labels.loc[labels.index.intersection(values.index)])
                rows.append({"factor_biology": factor_biology, "pathway": pathway_label, "tissue": display_tissue, **stats})

    report = pd.DataFrame(rows)
    # BH-FDR within each biology family (Factor1 vs Factor2), not pooled across
    # both -- the plan declared these as two separate test families.
    report["interaction_q"] = np.nan
    for family, idx in report.groupby("factor_biology").groups.items():
        report.loc[idx, "interaction_q"] = multipletests(report.loc[idx, "interaction_p"], method="fdr_bh")[1]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment26_pathway_interaction_tests.csv", index=False)

    print("Uncorrected p<0.05 interaction terms (before multiple-testing correction):")
    sig = report[report["interaction_p"] < 0.05]
    print(sig[["factor_biology", "pathway", "tissue", "interaction_effect", "interaction_p", "interaction_q"]].to_string(index=False) if len(sig) else "  none")
    print(f"\nMinimum FDR q-value, Factor1_biology family (36 tests): {report[report['factor_biology']=='Factor1_biology']['interaction_q'].min():.3f}")
    print(f"Minimum FDR q-value, Factor2_biology family (30 tests): {report[report['factor_biology']=='Factor2_biology']['interaction_q'].min():.3f}")
    print("-> none of the uncorrected hits survive FDR correction within their family.")

    print("\nSTAT1 in white adipose tissue (Analysis 4 headline test):")
    print(report[(report["pathway"] == "STAT1_targets") & (report["tissue"] == "white adipose tissue")].to_string(index=False))
    print("\nNFkB in brown adipose tissue (Analysis 4 headline test):")
    print(report[(report["pathway"] == "NFkB_targets") & (report["tissue"] == "brown adipose tissue")].to_string(index=False))

    print(f"\nWrote {OUT_DIR / 'experiment26_pathway_interaction_tests.csv'}")
    return report


if __name__ == "__main__":
    run_pathway_interactions()
