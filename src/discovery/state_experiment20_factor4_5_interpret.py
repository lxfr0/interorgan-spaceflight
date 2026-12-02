"""Discovery Project reframing -- full characterization of Factor4 and
Factor5 while excluding the statistically null
Factor3 and characterize these instead (both show a significant
genotype main effect: Factor4 p=0.032, Factor5 p=0.021, no flight or
interaction effect -- Experiment 18). Same tissue/category composition
method as Factor1/2/3 (Experiment 9/12), but reporting genotype means
(Nrf2KO vs Wild Type) rather than flight means, since that's the effect
these factors actually carry.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import pandas as pd

from discovery.state_experiment8_mofa import run_mofa
from discovery.state_experiment9_mofa_interpret import factor_category_composition, factor_tissue_composition, program_category_lookup

OUT_DIR = Path("results/state_matrix")


def top_programs_for_factor(loadings: pd.DataFrame, factor: str, category_lookup: dict[str, str], top_n: int = 15) -> pd.DataFrame:
    sub = loadings[[factor, "tissue"]].copy()
    sub["program"] = [idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index]
    sub["category"] = sub["program"].map(category_lookup)
    sub["abs_loading"] = sub[factor].abs()
    return sub.sort_values("abs_loading", ascending=False).head(top_n)[["tissue", "program", "category", factor]]


def run_factor4_5_interpretation() -> dict:
    result = run_mofa()
    scores, loadings, labels = result["scores"], result["loadings"], result["labels"]
    category_lookup = program_category_lookup()

    results = {}
    for factor in ["Factor4", "Factor5"]:
        print(f"\n=== {factor} ===")
        joined = scores[[factor]].join(labels)
        geno_means = joined.groupby("genotype")[factor].mean()
        print(f"Mean by genotype: {geno_means.round(3).to_dict()}")

        tissue_comp = factor_tissue_composition(loadings, factor)
        print(f"\n{factor} tissue composition:")
        print(tissue_comp.round(3))

        cat_comp = factor_category_composition(loadings, factor, category_lookup)
        print(f"\n{factor} category composition:")
        print(cat_comp.round(3))

        top_programs = top_programs_for_factor(loadings, factor, category_lookup)
        print(f"\n{factor} top 15 (tissue, program) loadings:")
        print(top_programs.to_string(index=False))

        tissue_comp.to_csv(OUT_DIR / f"experiment20_{factor.lower()}_tissue_composition.csv", header=["variance_share"])
        cat_comp.to_csv(OUT_DIR / f"experiment20_{factor.lower()}_category_composition.csv", header=["variance_share"])
        top_programs.to_csv(OUT_DIR / f"experiment20_{factor.lower()}_top_programs.csv", index=False)

        results[factor] = {
            "genotype_means": geno_means,
            "tissue_composition": tissue_comp,
            "category_composition": cat_comp,
            "top_programs": top_programs,
        }

    print(f"\nWrote Factor4/Factor5 interpretation tables to {OUT_DIR}")
    return results


if __name__ == "__main__":
    run_factor4_5_interpretation()
