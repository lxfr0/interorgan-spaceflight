"""Phase 2: within-tissue normalization and program scoring, for both the
confirmatory node set (config/confirmatory_nodes.json, ~16-24 nodes) and
the secondary atlas (config/secondary_atlas.json, ~30-50 programs). See
PROJECT_PROTOCOL.md "Phase 2".

Per tissue, never pooled: DESeq2-style median-of-ratios size factors +
log2(normalized+1) pseudo-VST (same documented pydeseq2/anndata
environment substitution as ../NASAOrganCordinationProject's Phase 1) ->
map ENSMUSG to uppercased mouse gene symbol -> **two** program-scoring
methods, required to agree (PROJECT_PROTOCOL.md Phase 2):
  1. "mean" -- ssGSEA (gseapy), a rank-weighted enrichment score.
  2. "rank" -- a singscore-style score: for each sample, rank all
     detected genes (dense, ascending), take the gene set's mean
     percentile rank. Simpler than ssGSEA and sensitive to a different
     part of the distribution, which is the point of using two methods.
Both are z-scored within tissue before use downstream.

Axis-4 ("stress-repair") confirmatory nodes have tissue=None in
confirmatory_nodes.json, meaning "pooled across the 6 primary tissues" --
this script computes them in every primary tissue like any other program,
then averages across tissue per mouse per method to produce the single
pooled node value used by Phase 4-6.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import numpy as np
import pandas as pd

from common.gene_id_mapping import get_mapping
from common.sample_map import EXTENDED_TISSUES, PRIMARY_TISSUES, build_sample_map, load_runsheet

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
CONFIRMATORY_PATH = Path("config/confirmatory_nodes.json")
SECONDARY_PATH = Path("config/secondary_atlas.json")
OUT_DIR = Path("results/pathway_scores")

ALL_SCORE_TISSUES = PRIMARY_TISSUES + EXTENDED_TISSUES


def median_of_ratios_size_factors(counts: pd.DataFrame) -> pd.Series:
    nonzero = counts[(counts > 0).all(axis=1)]
    log_counts = np.log(nonzero)
    log_ref = log_counts.mean(axis=1)
    size_factors = np.exp(log_counts.sub(log_ref, axis=0).median(axis=0))
    return size_factors


def normalize_tissue(counts: pd.DataFrame) -> pd.DataFrame:
    size_factors = median_of_ratios_size_factors(counts)
    return np.log2(counts.div(size_factors, axis=1) + 1)


def map_to_symbol(expr: pd.DataFrame) -> pd.DataFrame:
    mapping = get_mapping(list(expr.index))
    mapping = mapping.set_index("ensembl_id")["symbol"].str.upper()
    expr = expr.join(mapping, how="inner")
    return expr.groupby("symbol").mean()


def mean_score(expr_by_symbol: pd.DataFrame, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    """ssGSEA NES per sample x gene set."""
    import gseapy

    res = gseapy.ssgsea(
        data=expr_by_symbol, gene_sets=gene_sets, outdir=None,
        sample_norm_method="rank", min_size=5, threads=4, no_plot=True,
    )
    return res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)


def rank_score(expr_by_symbol: pd.DataFrame, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    """singscore-style: mean percentile rank (0-1, ascending) of each gene
    set's detected genes, per sample."""
    ranks = expr_by_symbol.rank(axis=0, method="average") / len(expr_by_symbol)
    scores = {}
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in ranks.index]
        if len(present) < 5:
            continue
        scores[name] = ranks.loc[present].mean(axis=0)
    return pd.DataFrame(scores)


def zscore_within_tissue(df: pd.DataFrame) -> pd.DataFrame:
    return (df - df.mean()) / df.std(ddof=1)


def load_gene_sets_for_tissue(tissue: str, confirmatory: dict, secondary: dict) -> dict[str, list[str]]:
    gene_sets = {}
    for name, info in confirmatory.items():
        if info["tissue"] == tissue or (info["tissue"] is None and tissue in PRIMARY_TISSUES):
            gene_sets[name] = info["genes"]
    for name, info in secondary.items():
        gene_sets[f"SEC::{name}"] = info["genes"]
    return gene_sets


def run_phase2() -> None:
    confirmatory = json.loads(CONFIRMATORY_PATH.read_text())
    secondary = json.loads(SECONDARY_PATH.read_text())

    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=ALL_SCORE_TISSUES)

    confirmatory_rows, secondary_rows, concordance_rows = [], [], []

    for tissue in ALL_SCORE_TISSUES:
        if tissue not in sample_map.columns:
            continue
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        print(f"{tissue}: {len(sample_ids)} mice")

        counts = counts_all[sample_ids]
        vst_like = normalize_tissue(counts)
        expr_by_symbol = map_to_symbol(vst_like)

        gene_sets = load_gene_sets_for_tissue(tissue, confirmatory, secondary)
        mean_s = mean_score(expr_by_symbol, gene_sets).loc[sample_ids]
        rank_s = rank_score(expr_by_symbol, gene_sets).loc[sample_ids]

        mean_s.index = tissue_samples["mouse"].values
        rank_s.index = tissue_samples["mouse"].values
        mean_z = zscore_within_tissue(mean_s)
        rank_z = zscore_within_tissue(rank_s[mean_s.columns.intersection(rank_s.columns)])

        common_cols = mean_z.columns.intersection(rank_z.columns)
        for col in common_cols:
            r = mean_z[col].corr(rank_z[col])
            concordance_rows.append({"tissue": tissue, "program": col, "mean_rank_correlation": r})

        mouse_labels = tissue_samples.set_index("mouse")[["genotype", "flight"]]
        for col in common_cols:
            is_confirmatory = col in confirmatory
            target_rows = confirmatory_rows if is_confirmatory else secondary_rows
            for method, series in [("mean", mean_z[col]), ("rank", rank_z[col])]:
                for mouse, value in series.items():
                    target_rows.append(
                        {
                            "mouse": mouse,
                            "tissue": tissue,
                            "program": col,
                            "method": method,
                            "score": value,
                            "genotype": mouse_labels.loc[mouse, "genotype"],
                            "flight": mouse_labels.loc[mouse, "flight"],
                        }
                    )

    confirmatory_df = pd.DataFrame(confirmatory_rows)
    secondary_df = pd.DataFrame(secondary_rows)
    concordance_df = pd.DataFrame(concordance_rows)

    # pool axis-4 (tissue=None) confirmatory nodes across the 6 primary tissues
    axis4_nodes = [n for n, info in confirmatory.items() if info["tissue"] is None]
    pooled = (
        confirmatory_df[confirmatory_df["program"].isin(axis4_nodes) & confirmatory_df["tissue"].isin(PRIMARY_TISSUES)]
        .groupby(["mouse", "program", "method", "genotype", "flight"], as_index=False)["score"].mean()
    )
    pooled["tissue"] = "pooled_primary_6"
    tissue_specific = confirmatory_df[~confirmatory_df["program"].isin(axis4_nodes)]
    confirmatory_final = pd.concat([tissue_specific, pooled], ignore_index=True)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    confirmatory_final.to_csv(OUT_DIR / "confirmatory_matrix.csv", index=False)
    secondary_df.to_csv(OUT_DIR / "secondary_matrix.csv", index=False)
    concordance_df.to_csv(OUT_DIR / "score_concordance.csv", index=False)

    print(f"\nWrote {OUT_DIR/'confirmatory_matrix.csv'}: {confirmatory_final.shape[0]} rows")
    print(f"Wrote {OUT_DIR/'secondary_matrix.csv'}: {secondary_df.shape[0]} rows")
    print(f"Wrote {OUT_DIR/'score_concordance.csv'}: mean mean-vs-rank correlation = {concordance_df['mean_rank_correlation'].mean():.3f}")


if __name__ == "__main__":
    run_phase2()
