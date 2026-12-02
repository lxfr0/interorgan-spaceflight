"""Discovery Project reframing -- candidate regulator analysis: "what
regulators drive Factor 1 (and Factor 2)?"

Not a full DoRothEA/PROGENy/VIPER pipeline (those infer genome-wide TF
activity from a large curated regulon collection, and installing/
validating that pipeline is a substantial undertaking on its own).
Instead, a targeted, declared substitute: score each of five literature-
curated candidate regulators' *mouse* target-gene sets (TRRUST database,
via Enrichr, "<TF> mouse") with the same ssGSEA machinery already used
for every other program score in this project, per tissue, then
correlate those regulator-activity-proxy scores against Factor1 and
Factor2. This answers the same question (which regulator's targets look
active where the state-defining factors are) without a new inference
framework; it is a real limitation that this is targeted at 5
candidates rather than genome-wide, declared here rather than silently
assumed.

Candidates, per the plan: NRF2 (NFE2L2), HIF1A, PPAR (PPARA + PPARG +
PPARD averaged), FOXO (FOXO1 + FOXO3 averaged), NF-kB (NFKB1 + RELA
averaged).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
import requests

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")

REGULATOR_TF_GROUPS = {
    "NRF2": ["NFE2L2 mouse"],
    "HIF1A": ["HIF1A mouse"],
    "PPAR": ["PPARA mouse", "PPARG mouse", "PPARD mouse"],
    "FOXO": ["FOXO1 mouse", "FOXO3 mouse"],
    "NFkB": ["NFKB1 mouse", "RELA mouse"],
}


def fetch_trrust_targets() -> dict[str, list[str]]:
    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRRUST_Transcription_Factors_2019",
        timeout=60,
    )
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        sets[fields[0]] = [g for g in fields[2:] if g]
    return sets


def build_regulator_gene_sets() -> dict[str, list[str]]:
    trrust = fetch_trrust_targets()
    regulator_sets = {}
    for regulator, tf_names in REGULATOR_TF_GROUPS.items():
        genes = set()
        for tf in tf_names:
            genes.update(g.upper() for g in trrust.get(tf, []))
        regulator_sets[regulator] = sorted(genes)
        print(f"{regulator}: {len(genes)} target genes (from {tf_names})")
    return regulator_sets


def score_regulators_per_tissue(regulator_sets: dict[str, list[str]]) -> pd.DataFrame:
    import gseapy

    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)

    rows = []
    for tissue in PRIMARY_TISSUES:
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        print(f"Scoring regulators in {tissue} ({len(sample_ids)} mice)...")

        counts = counts_all[sample_ids]
        vst_like = normalize_tissue(counts)
        expr_by_symbol = map_to_symbol(vst_like)

        res = gseapy.ssgsea(
            data=expr_by_symbol, gene_sets=regulator_sets, outdir=None,
            sample_norm_method="rank", min_size=5, threads=4, no_plot=True,
        )
        wide = res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)
        wide = wide.loc[sample_ids]
        wide.index = tissue_samples["mouse"].values
        z = (wide - wide.mean()) / wide.std(ddof=1)

        long = z.reset_index().melt(id_vars="index", var_name="regulator", value_name="score_z")
        long = long.rename(columns={"index": "mouse"})
        long["tissue"] = tissue
        rows.append(long)

    return pd.concat(rows, ignore_index=True)


def correlate_with_factors(regulator_scores: pd.DataFrame, factor_scores: pd.DataFrame) -> pd.DataFrame:
    wide = regulator_scores.pivot_table(index="mouse", columns=["tissue", "regulator"], values="score_z")
    wide.columns = [f"{t}::{r}" for t, r in wide.columns]

    rows = []
    for factor in ["Factor1", "Factor2"]:
        for col in wide.columns:
            common = wide[col].dropna().index.intersection(factor_scores.index)
            corr = wide.loc[common, col].corr(factor_scores.loc[common, factor])
            tissue, regulator = col.split("::")
            rows.append({"factor": factor, "tissue": tissue, "regulator": regulator, "correlation": corr})
    return pd.DataFrame(rows)


def run_regulator_analysis() -> pd.DataFrame:
    regulator_sets = build_regulator_gene_sets()
    regulator_scores = score_regulators_per_tissue(regulator_sets)

    factor_scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    corr_report = correlate_with_factors(regulator_scores, factor_scores)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    regulator_scores.to_csv(OUT_DIR / "experiment14_regulator_scores.csv", index=False)
    corr_report.to_csv(OUT_DIR / "experiment14_regulator_factor_correlations.csv", index=False)

    print("\nTop |correlation| regulator-tissue-factor associations:")
    print(corr_report.reindex(corr_report["correlation"].abs().sort_values(ascending=False).index).head(20).to_string(index=False))
    print(f"\nWrote regulator scores and correlations to {OUT_DIR}")
    return corr_report


if __name__ == "__main__":
    run_regulator_analysis()
