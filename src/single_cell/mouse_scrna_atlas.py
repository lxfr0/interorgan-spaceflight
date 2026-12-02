"""Tier 1 of the re-prioritized validation plan: mouse single-cell
mapping. OSD-402 (femur bone marrow) and OSD-403 (humerus bone marrow),
RRRM-2 mission, 16 samples each (FLT/GC x LAR-OLD/LAR-YNG x 4 mice),
10x Genomics scRNA-seq, STARsolo GeneFull-quantified (pre-mRNA-inclusive
counts). Only the `filtered/` (already cell-called) matrices are used --
not the raw barcode matrices, and not FASTQ/BAM, per the declared
download scope.

Goal: which cells generate the bulk-discovered Factor1 (HIF1A/hypoxia/
metabolic/cholesterol) and Factor2 (STAT1/STAT2/IRF9/interferon) signals?
Bone marrow cannot answer this for hepatocytes/adipocytes (Factor1's
Liver/BAT/WAT-heavy loadings) -- a declared, expected limitation -- but
it can identify which hematopoietic/immune/stromal populations carry
each signature, directly testing the Factor2 immune-cell hypothesis and
partially testing Factor1 in the immune/progenitor compartment.

Cell-type annotation uses declared marker gene panels (canonical mouse
bone marrow populations), not a black-box classifier (celltypist is not
installed in this environment) -- the same "declared substitute"
convention used throughout this project's regulator-activity scoring.
"""

__author__ = "Alexander Rahman"
from pathlib import Path
import re

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from scipy.sparse import csr_matrix

import anndata as ad

DATA_DIRS = {"OSD-402": ("data/raw/OSD-402", "Femur"), "OSD-403": ("data/raw/OSD-403", "Humerus")}
OUT_DIR = Path("results/mouse_scrna")
FIG_DIR = Path("figures")

SAMPLE_NAME_RE = re.compile(r"RRRM2_(Femur|Humerus)_BM_(FLT|GC)_LAR_(OLD|YNG)_([A-Z]+\d+)")

MARKER_PANELS = {
    "HSC_Progenitor": ["Kit", "Cd34", "Flt3", "Mpo", "Elane", "Ctsg"],
    "Erythroid": ["Gata1", "Klf1", "Hba-a1", "Hba-a2", "Hbb-bs", "Gypa"],
    "Megakaryocyte": ["Pf4", "Itga2b", "Vwf", "Gp9"],
    "Neutrophil_Granulocyte": ["S100a8", "S100a9", "Ly6g", "Camp", "Ngp"],
    "Monocyte_Macrophage": ["Cd14", "Lyz2", "Csf1r", "Ly6c2", "Fcgr1"],
    "Dendritic_Cell": ["Itgax", "Batf3", "Xcr1", "Siglech"],
    "B_Cell": ["Cd19", "Ms4a1", "Cd79a", "Cd79b", "Vpreb1"],
    "T_Cell": ["Cd3e", "Cd3d", "Cd8a", "Cd4"],
    "NK_Cell": ["Ncr1", "Klrb1c", "Nkg7", "Gzma"],
    "Stromal_Osteolineage": ["Col1a1", "Lepr", "Cxcl12", "Pdgfrb", "Sp7", "Bglap"],
}


def load_sample(sample_dir: Path, tissue: str) -> ad.AnnData:
    m = SAMPLE_NAME_RE.search(sample_dir.name)
    if m is None:
        raise ValueError(f"Unrecognized sample directory name: {sample_dir.name}")
    _, flight, age, mouse_id = m.groups()

    filtered = sample_dir / "filtered"
    features = pd.read_csv(filtered / "features.tsv", sep="\t", header=None, names=["ensembl_id", "gene_symbol", "feature_type"])
    barcodes = pd.read_csv(filtered / "barcodes.tsv", sep="\t", header=None, names=["barcode"])
    mat = mmread(filtered / "matrix.mtx").tocsr().T  # STARsolo mtx is genes x cells -> transpose to cells x genes

    var = features.set_index("gene_symbol")
    var.index = var.index.where(~var.index.duplicated(keep="first"),
                                 var["ensembl_id"])  # dedup gene symbols by falling back to ensembl id
    obs = pd.DataFrame({
        "sample": sample_dir.name, "mouse_id": mouse_id, "tissue": tissue,
        "flight": "Space Flight" if flight == "FLT" else "Ground control",
        "age_group": age,
    }, index=barcodes["barcode"].values)

    adata = ad.AnnData(X=csr_matrix(mat), obs=obs, var=var)
    adata.var_names_make_unique()
    adata.obs_names = [f"{mouse_id}_{tissue}_{bc}" for bc in adata.obs_names]
    return adata


def build_raw_atlas() -> ad.AnnData:
    adatas = []
    for osd_id, (root, tissue) in DATA_DIRS.items():
        root_path = Path(root)
        sample_dirs = sorted(root_path.glob("*_GeneFull_extracted/*_GeneFull"))
        print(f"{osd_id} ({tissue}): found {len(sample_dirs)} extracted samples")
        for sample_dir in sample_dirs:
            print(f"  loading {sample_dir.name}...")
            adatas.append(load_sample(sample_dir, tissue))

    print(f"\nConcatenating {len(adatas)} samples...")
    atlas = ad.concat(adatas, join="outer", fill_value=0)
    atlas.var_names_make_unique()
    print(f"Raw atlas: {atlas.n_obs} cells x {atlas.n_vars} genes")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    atlas.write_h5ad(OUT_DIR / "mouse_scrna_raw_atlas.h5ad")
    print(f"Wrote {OUT_DIR / 'mouse_scrna_raw_atlas.h5ad'}")
    return atlas


def qc_filter_and_process(atlas: ad.AnnData) -> ad.AnnData:
    atlas.var["mt"] = atlas.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(atlas, qc_vars=["mt"], inplace=True, percent_top=None)

    n_before = atlas.n_obs
    atlas = atlas[
        (atlas.obs["n_genes_by_counts"] >= 200) &
        (atlas.obs["n_genes_by_counts"] <= 6000) &
        (atlas.obs["pct_counts_mt"] < 15) &
        (atlas.obs["total_counts"] >= 500)
    ].copy()
    print(f"QC filter: {n_before} -> {atlas.n_obs} cells "
          f"(min_genes=200, max_genes=6000, pct_mt<15, min_counts=500)")

    atlas.layers["counts"] = atlas.X.copy()
    sc.pp.normalize_total(atlas, target_sum=1e4)
    sc.pp.log1p(atlas)
    atlas.raw = atlas

    sc.pp.highly_variable_genes(atlas, n_top_genes=2000, batch_key="sample")
    atlas_hvg = atlas[:, atlas.var["highly_variable"]].copy()
    sc.pp.scale(atlas_hvg, max_value=10)
    sc.tl.pca(atlas_hvg, n_comps=30)
    atlas.obsm["X_pca"] = atlas_hvg.obsm["X_pca"]

    sc.pp.neighbors(atlas, n_neighbors=15, n_pcs=30)
    sc.tl.leiden(atlas, resolution=1.0, flavor="igraph", n_iterations=2)
    sc.tl.umap(atlas)

    print(f"Clustering: {atlas.obs['leiden'].nunique()} leiden clusters")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    atlas.write_h5ad(OUT_DIR / "mouse_scrna_processed_atlas.h5ad")
    print(f"Wrote {OUT_DIR / 'mouse_scrna_processed_atlas.h5ad'}")
    return atlas


def annotate_clusters(atlas: ad.AnnData) -> ad.AnnData:
    for cell_type, genes in MARKER_PANELS.items():
        present = [g for g in genes if g in atlas.var_names]
        missing = set(genes) - set(present)
        if missing:
            print(f"  ({cell_type}: marker(s) not found -- {missing})")
        if present:
            sc.tl.score_genes(atlas, present, score_name=f"marker_score__{cell_type}")

    score_cols = [f"marker_score__{ct}" for ct in MARKER_PANELS if f"marker_score__{ct}" in atlas.obs.columns]
    cluster_scores = atlas.obs.groupby("leiden")[score_cols].mean()
    cluster_scores.columns = [c.replace("marker_score__", "") for c in cluster_scores.columns]
    cluster_annotation = cluster_scores.idxmax(axis=1)

    atlas.obs["cell_type"] = atlas.obs["leiden"].map(cluster_annotation)
    print("\nCluster -> cell type annotation (by max mean marker score):")
    print(cluster_annotation.to_string())

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cluster_scores.to_csv(OUT_DIR / "mouse_scrna_cluster_marker_scores.csv")
    atlas.obs.to_csv(OUT_DIR / "mouse_scrna_cell_annotations.csv")
    atlas.write_h5ad(OUT_DIR / "mouse_scrna_annotated_atlas.h5ad")
    print(f"Wrote annotated atlas to {OUT_DIR}")
    return atlas


def run_build_atlas():
    print("=== Step 1: load and concatenate samples ===")
    atlas = build_raw_atlas()

    print("\n=== Step 2: QC filter, normalize, cluster ===")
    atlas = qc_filter_and_process(atlas)

    print("\n=== Step 3: annotate clusters by marker score ===")
    atlas = annotate_clusters(atlas)

    return atlas


if __name__ == "__main__":
    run_build_atlas()
