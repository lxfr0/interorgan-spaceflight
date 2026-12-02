"""Nrf2 x flight interaction round -- score Hallmark Hypoxia per mouse
per tissue (the one Factor1-biology pathway not already in the
secondary atlas or regulator panel; used only for gene-level GSEA in
Experiment 17, not as a per-mouse score). Reuses the same
normalize/map/ssGSEA pipeline as every other program score in this
project.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import pandas as pd

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")


def fetch_hypoxia_gene_set() -> dict[str, list[str]]:
    import requests

    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020", timeout=60
    )
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] == "Hypoxia":
            return {"Hallmark_Hypoxia": [g for g in fields[2:] if g]}
    raise SystemExit("Hypoxia gene set not found")


def score_hypoxia_per_tissue() -> pd.DataFrame:
    import gseapy

    gene_sets = fetch_hypoxia_gene_set()
    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)

    rows = []
    for tissue in PRIMARY_TISSUES:
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        print(f"Scoring Hallmark_Hypoxia in {tissue} ({len(sample_ids)} mice)...")

        counts = counts_all[sample_ids]
        vst_like = normalize_tissue(counts)
        expr_by_symbol = map_to_symbol(vst_like)

        res = gseapy.ssgsea(
            data=expr_by_symbol, gene_sets=gene_sets, outdir=None,
            sample_norm_method="rank", min_size=5, threads=4, no_plot=True,
        )
        wide = res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)
        wide = wide.loc[sample_ids]
        wide.index = tissue_samples["mouse"].values
        z = (wide - wide.mean()) / wide.std(ddof=1)

        long = z.reset_index().melt(id_vars="index", var_name="program", value_name="score_z")
        long = long.rename(columns={"index": "mouse"})
        long["tissue"] = tissue
        rows.append(long)

    result = pd.concat(rows, ignore_index=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT_DIR / "experiment25_hypoxia_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment25_hypoxia_scores.csv'}")
    return result


if __name__ == "__main__":
    score_hypoxia_per_tissue()
