"""Discovery Project reframing -- full interpretation of every
significant MOFA+ factor, not just Factor1. Per PROJECT_PROTOCOL.md's
addendum, Factor1 (p=0.006) and Factor2 (p=0.008) both separate flight
from ground; Factor3 is marginal (p=0.065). This module runs the same
tissue/category composition analysis Experiment 9 ran for Factor1 alone,
for Factor2 and Factor3 too, so Factor2 isn't left unexamined.

"Pathway enrichment" (GO/KEGG/Reactome/Hallmark) is answered the same
way as before: via the secondary atlas's own frozen category labels,
not a fresh enrichment run, since the features are already pathway-level
-- reported per-program (not just per-category) here as well, so
individual leading pathways are visible, not just the category rollup.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import pandas as pd

from discovery.state_experiment9_mofa_interpret import (
    factor_category_composition,
    factor_flight_test,
    factor_tissue_composition,
    program_category_lookup,
    run_mofa,
)
import numpy as np

OUT_DIR = Path("results/state_matrix")


def top_programs_for_factor(loadings: pd.DataFrame, factor: str, category_lookup: dict[str, str], top_n: int = 15) -> pd.DataFrame:
    sub = loadings[[factor, "tissue"]].copy()
    sub["program"] = [idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index]
    sub["category"] = sub["program"].map(category_lookup)
    sub["abs_loading"] = sub[factor].abs()
    return sub.sort_values("abs_loading", ascending=False).head(top_n)[["tissue", "program", "category", factor]]


def run_factor2_and_3_interpretation(seed: int = 0) -> dict:
    result = run_mofa()
    scores, loadings, labels = result["scores"], result["loadings"], result["labels"]
    category_lookup = program_category_lookup()
    rng = np.random.default_rng(seed)

    results = {}
    for factor in ["Factor2", "Factor3"]:
        print(f"\n=== {factor} ===")
        observed, p = factor_flight_test(scores, labels, factor, rng)
        print(f"Flight-ground difference: {observed:.4f}, permutation p={p:.4f}")

        tissue_comp = factor_tissue_composition(loadings, factor)
        print(f"\n{factor} tissue composition:")
        print(tissue_comp.round(3))

        cat_comp = factor_category_composition(loadings, factor, category_lookup)
        print(f"\n{factor} category composition:")
        print(cat_comp.round(3))

        top_programs = top_programs_for_factor(loadings, factor, category_lookup)
        print(f"\n{factor} top 15 (tissue, program) loadings:")
        print(top_programs.to_string(index=False))

        # genotype association, per the plan's "is it genotype-specific?" question
        joined = scores[[factor]].join(labels)
        geno_means = joined.groupby("genotype")[factor].mean()
        print(f"\n{factor} mean by genotype: {geno_means.round(3).to_dict()}")

        tissue_comp.to_csv(OUT_DIR / f"experiment12_{factor.lower()}_tissue_composition.csv", header=["variance_share"])
        cat_comp.to_csv(OUT_DIR / f"experiment12_{factor.lower()}_category_composition.csv", header=["variance_share"])
        top_programs.to_csv(OUT_DIR / f"experiment12_{factor.lower()}_top_programs.csv", index=False)

        results[factor] = {
            "permutation_p": p,
            "flight_ground_diff": observed,
            "tissue_composition": tissue_comp,
            "category_composition": cat_comp,
            "top_programs": top_programs,
            "genotype_means": geno_means,
        }

    print(f"\nWrote Factor2/Factor3 interpretation tables to {OUT_DIR}")
    return results


if __name__ == "__main__":
    run_factor2_and_3_interpretation()
