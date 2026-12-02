"""Discovery Project reframing -- Phase 1, step 2 of the "strengthen
HIF1A" plan: real gene-level enrichment, not just score correlation.

Per tissue: correlate every detected gene's own expression (VST-like,
symbol-mapped) against the mouse's Adaptation State Score (the sign-
corrected Factor1, oriented so higher = more flight-like) across the 24
mice, producing a ranked gene list (positive correlation = gene rises
with the adaptation state). Run gseapy.prerank against independent gene
sets -- HIF1A's own TRRUST mouse target list, plus Hallmark Hypoxia,
Glycolysis, and Angiogenesis (frozen, standard MSigDB sets, not derived
from anything in this project) -- to test whether Factor1-associated
genes are enriched for these programs, which is a materially stronger
claim than "the pathway score correlates with the factor" (Experiment
14/16), since it works from individual genes and an independent
statistical framework (GSEA), not the same ssGSEA scores already used
to define the factor in the first place.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import pandas as pd
import requests

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from discovery.state_experiment14_regulators import fetch_trrust_targets

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")

INDEPENDENT_GENE_SETS_TO_FETCH = {
    "Hallmark_Hypoxia": ("MSigDB_Hallmark_2020", "Hypoxia"),
    "Hallmark_Glycolysis": ("MSigDB_Hallmark_2020", "Glycolysis"),
    "Hallmark_Angiogenesis": ("MSigDB_Hallmark_2020", "Angiogenesis"),
}


def fetch_hallmark_sets() -> dict[str, list[str]]:
    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020", timeout=60
    )
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        sets[fields[0]] = [g for g in fields[2:] if g]
    return sets


def build_independent_gene_sets() -> dict[str, list[str]]:
    hallmark = fetch_hallmark_sets()
    trrust = fetch_trrust_targets()
    gene_sets = {
        "HIF1A_targets_TRRUST": [g.upper() for g in trrust.get("HIF1A mouse", [])],
    }
    for label, (_, hallmark_name) in INDEPENDENT_GENE_SETS_TO_FETCH.items():
        gene_sets[label] = hallmark[hallmark_name]
    for name, genes in gene_sets.items():
        print(f"{name}: {len(genes)} genes")
    return gene_sets


def per_tissue_ranked_list(tissue: str, adaptation_score: pd.Series) -> pd.Series:
    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)
    tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
    sample_ids = tissue_samples[tissue].tolist()

    counts = counts_all[sample_ids]
    vst_like = normalize_tissue(counts)
    expr_by_symbol = map_to_symbol(vst_like)
    expr_by_symbol.columns = tissue_samples.set_index(tissue).loc[expr_by_symbol.columns, "mouse"].values

    common_mice = expr_by_symbol.columns.intersection(adaptation_score.index)
    expr = expr_by_symbol[common_mice]
    score = adaptation_score.loc[common_mice]

    corr = expr.apply(lambda row: row.corr(score), axis=1)
    return corr.dropna().sort_values(ascending=False)


def run_gene_enrichment(tissues: list[str] | None = None) -> pd.DataFrame:
    import gseapy

    tissues = tissues or PRIMARY_TISSUES
    adaptation_score = pd.read_csv("results/state_matrix/experiment9_adaptation_state_score.csv", index_col=0)[
        "adaptation_state_score"
    ]
    gene_sets = build_independent_gene_sets()

    rows = []
    for tissue in tissues:
        print(f"\nBuilding ranked gene list for {tissue}...")
        ranked = per_tissue_ranked_list(tissue, adaptation_score)
        print(f"  {len(ranked)} genes ranked, top corr={ranked.iloc[0]:.3f}, bottom corr={ranked.iloc[-1]:.3f}")

        pre_res = gseapy.prerank(
            rnk=ranked, gene_sets=gene_sets, min_size=5, max_size=2000,
            permutation_num=1000, outdir=None, seed=0, threads=4, no_plot=True,
        )
        res_df = pre_res.res2d
        res_df["tissue"] = tissue
        rows.append(res_df)
        print(res_df[["Term", "NES", "NOM p-val", "FDR q-val"]].to_string(index=False))

    report = pd.concat(rows, ignore_index=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment17_gene_level_enrichment.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment17_gene_level_enrichment.csv'}")
    return report


if __name__ == "__main__":
    run_gene_enrichment()
