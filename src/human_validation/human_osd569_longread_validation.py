"""Third 'nice to have' item: OSD-569 (Inspiration4 whole blood, direct
long-read RNA-seq) was only partially used previously (CBC data only).
This script uses the actual per-sample gene expression data (featureCounts
+ salmon quantification, 4 astronauts x 4 timepoints: L-92, L-44, L-3,
R+1) that was sitting unused in the same file -- a genuine per-sample
count matrix, not a pre-computed DE table, which makes this the most
direct test in this project of the original ask: score the mouse
Factor1/Factor2 gene modules directly on human samples and test whether
the score changes after flight, exactly as done for the mouse bulk data.

Salmon-quantified, gene-length-normalized abundance (columns already
present in the source file) is used as ssGSEA input rather than raw
featureCounts, avoiding the need for a separate library-size
normalization step; ssGSEA itself is rank-based per sample regardless.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from single_cell.mouse_scrna_factor_modules import build_factor_gene_sets

OSD569_PATH = Path("data/raw/OSD-569/GLDS-561_long-readRNAseq_Direct_RNA_seq_Gene_Expression_Processed.xlsx")
ENSEMBL_MAP_PATH = Path("data/raw/OSD-569/ensembl_to_symbol.csv")
OUT_DIR = Path("results/human_validation")

SUBJECTS = ["C001", "C002", "C003", "C004"]
TIMEPOINTS = ["L-92", "L-44", "L-3", "R+1"]


def load_salmon_matrix() -> pd.DataFrame:
    wb = openpyxl.load_workbook(OSD569_PATH, read_only=True)
    ws = wb["I4-FP1"]
    rows = list(ws.iter_rows(values_only=True))

    header_subject = rows[7]
    header_timepoint = rows[8]
    salmon_cols = [i for i, v in enumerate(rows[6]) if v == "salmon"]

    col_labels = [f"{header_subject[i]}_{header_timepoint[i]}" for i in salmon_cols]
    data_rows = rows[10:]
    ensembl_ids = [r[0].split(".")[0] if r[0] else None for r in data_rows]
    values = [[r[i] for i in salmon_cols] for r in data_rows]

    df = pd.DataFrame(values, index=ensembl_ids, columns=col_labels)
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df[~df.index.duplicated(keep="first")]
    print(f"Loaded salmon matrix: {df.shape[0]} genes x {df.shape[1]} samples")
    return df


def map_to_gene_symbol(df: pd.DataFrame) -> pd.DataFrame:
    mapping = pd.read_csv(ENSEMBL_MAP_PATH)
    mapping = mapping.dropna(subset=["Gene name"]).drop_duplicates("Gene stable ID")
    id_to_symbol = mapping.set_index("Gene stable ID")["Gene name"]

    df = df.copy()
    df["symbol"] = df.index.map(id_to_symbol).str.upper()
    df = df.dropna(subset=["symbol"])
    df = df.groupby("symbol").mean()  # collapse multi-mapping genes by mean
    print(f"Mapped to {df.shape[0]} unique gene symbols")
    return df


def score_modules(expr_by_symbol: pd.DataFrame) -> pd.DataFrame:
    import gseapy

    gene_sets = build_factor_gene_sets()
    log_expr = np.log2(expr_by_symbol + 1)

    res = gseapy.ssgsea(
        data=log_expr, gene_sets=gene_sets, outdir=None,
        sample_norm_method="rank", min_size=5, threads=4, no_plot=True,
    )
    wide = res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)
    return wide


def longitudinal_test(scores: pd.DataFrame) -> pd.DataFrame:
    scores = scores.copy()
    scores["subject"] = [c.split("_")[0] for c in scores.index]
    scores["timepoint"] = [c.split("_")[1] for c in scores.index]
    scores["phase"] = scores["timepoint"].map(lambda t: "preflight" if t != "R+1" else "postflight")

    rows = []
    for module in ["Factor1_module", "Factor2_module"]:
        pre = scores[scores["phase"] == "preflight"].groupby("subject")[module].mean()
        post = scores[scores["phase"] == "postflight"].groupby("subject")[module].mean()
        common = pre.index.intersection(post.index)
        pre_c, post_c = pre.loc[common], post.loc[common]
        diff = post_c - pre_c
        try:
            _, wp = stats.wilcoxon(post_c, pre_c)
        except ValueError:
            wp = float("nan")
        rows.append({
            "module": module, "n_subjects": len(common),
            "mean_preflight_NES": pre_c.mean(), "mean_postflight_NES": post_c.mean(),
            "mean_diff_postvpre": diff.mean(),
            "per_subject_diff": "; ".join(f"{s}={v:.3f}" for s, v in diff.items()),
            "wilcoxon_p_Nis4_exploratory": wp,
        })
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human5_osd569_longread_module_scores.csv", index=False)
    print("\nOSD-569 direct long-read RNA-seq: Factor1/Factor2 module NES, postflight (R+1) vs preflight mean (N=4 astronauts):")
    print(report.to_string(index=False))
    return report


def run_osd569_validation():
    print("=== Step 1: load salmon-quantified per-sample matrix ===")
    salmon = load_salmon_matrix()

    print("\n=== Step 2: map ENSEMBL IDs to gene symbols ===")
    expr_by_symbol = map_to_gene_symbol(salmon)

    print("\n=== Step 3: score Factor1/Factor2 modules per sample (ssGSEA) ===")
    scores = score_modules(expr_by_symbol)
    scores.to_csv(OUT_DIR / "human5_osd569_per_sample_scores.csv")

    print("\n=== Step 4: longitudinal pre- vs post-flight test ===")
    report = longitudinal_test(scores)
    return report


if __name__ == "__main__":
    run_osd569_validation()
