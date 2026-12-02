"""Expanded exploratory tissue projection for the GSE295428 replication --
executes sensitivity_analyses_pre_specified item 4 and amendment 4 of
config/gse295428_replication_spec.json (locked BEFORE this script examined
any of the additional tissues' expression data).

Maps three OSD-457 tissues without a direct GSE295428 counterpart to
anatomically analogous GSE295428 tissues (locked in amendment 4):
  Cerebrum          -> Myeloid/Non-myeloid Forebrain/Hippocampus/Cerebellum
  white_adipose_tissue -> GAT, MAT, SCAT
  Temporal_Bone     -> Bone, Skeletal_Stem_Cells

Each analogue is tested independently (no forced cross-analogue combining)
with the identical frozen Factor1 projection formula and exact
age-stratified permutation design used for BAT/Liver. The 10 complete
(8/8) analogues are BH-corrected together as one family; Myeloid_Cerebellum
(7/8) is reported descriptively, excluded from that family (same treatment
as Liver).

Run: python src/replication/gse295428_expanded_tissue_analysis.py {download|analyze}
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from replication.gse295428_replication import (  # noqa: E402
    OUT_DIR, MANIFEST_PATH, RAW_DIR, PRIMARY_QC_VARIANT, QC_VARIANTS,
    median_of_ratios_normalize, score_frozen_programs, zscore_within_tissue,
    project_frozen_factor1, exact_age_stratified_permutation, load_sample_matrix,
)

DISCOVERY_LOADINGS = Path("results/state_matrix/experiment8_mofa_loadings.csv")

# Locked in amendment 4 -- osd457_tissue -> {gse295428_tissue: completeness}
# POST-FREEZE CORRECTION (still before any Factor1/2 scoring or testing):
# building pseudobulk (Stage 3-equivalent QC, primary variant: 200-2500
# genes, <=50% MT, >=50 final cells) found Skeletal_Stem_Cells,
# spaceflight_mouse3 has only 21 QC-passing cells (71 raw) -- below the
# 50-cell minimum. tissue_completeness.csv's "8/8 complete" status for this
# tissue reflected only METADATA completeness (non-'unknown' labels), not
# actual per-cell QC pass, exactly as GSM8947856 (Liver) was metadata-
# complete but functionally dead. Applying the IDENTICAL precedent already
# used for Liver/GSM8947856 and Myeloid_Cerebellum (demote to
# secondary/incomplete, 7/8 animals, excluded from the primary BH family) --
# not a new discretionary choice, and not driven by this animal's Factor1
# score (which was not yet computed when this exclusion was applied).
TISSUE_MAPPING = {
    "Cerebrum": {
        "Myeloid_Forebrain": "complete", "Myeloid_Hippocampus": "complete",
        "Non-myeloid_Forebrain": "complete", "Non-myeloid_Hippocampus": "complete",
        "Non-myeloid_Cerebellum": "complete", "Myeloid_Cerebellum": "incomplete",
    },
    "white_adipose_tissue": {"GAT": "complete", "MAT": "complete", "SCAT": "complete"},
    "Temporal_Bone": {"Bone": "complete", "Skeletal_Stem_Cells": "incomplete"},
}


def all_analogue_tissues() -> list[str]:
    return [t for mapping in TISSUE_MAPPING.values() for t in mapping]


def osd457_source_for(gse_tissue: str) -> str:
    for osd_tissue, mapping in TISSUE_MAPPING.items():
        if gse_tissue in mapping:
            return osd_tissue
    raise KeyError(gse_tissue)


def _gzip_is_valid(path: Path) -> bool:
    import gzip
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 20):
                pass
        return True
    except Exception:
        return False


def _download_with_retries(https_url: str, out_path: Path, n_retries: int = 4) -> None:
    import requests

    last_exc = None
    for attempt in range(n_retries):
        try:
            r = requests.get(https_url, timeout=180, stream=True)
            r.raise_for_status()
            with open(out_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
            if not _gzip_is_valid(out_path):
                raise IOError(f"downloaded file failed gzip integrity check: {out_path}")
            return
        except Exception as e:
            last_exc = e
            print(f"    attempt {attempt + 1}/{n_retries} failed ({e}); retrying..." if attempt < n_retries - 1
                  else f"    attempt {attempt + 1}/{n_retries} failed ({e}); giving up.")
            if out_path.exists():
                out_path.unlink()
    raise last_exc


def download_expanded_tissues() -> pd.DataFrame:
    """Verifies gzip integrity before treating any pre-existing file as
    already downloaded -- a prior run left a truncated matrix.mtx.gz
    (interrupted by a read timeout) that would otherwise have been silently
    accepted as complete on resume. Retries transient network failures
    (NCBI FTP read timeouts observed in practice) up to 4 times per file."""
    import hashlib

    manifest = pd.read_csv(MANIFEST_PATH)
    tissues = all_analogue_tissues()
    sub = manifest[manifest["tissue"].isin(tissues) & ~manifest["is_unknown"]].copy()
    expected_per_tissue = {t: (7 if TISSUE_MAPPING[osd457_source_for(t)][t] == "incomplete" else 8) for t in tissues}
    for t in tissues:
        n = (sub["tissue"] == t).sum()
        if n != expected_per_tissue[t]:
            raise SystemExit(f"Expected {expected_per_tissue[t]} usable {t} samples, found {n} -- check manifest before downloading.")

    rows = []
    for _, row in sub.iterrows():
        gsm, tissue = row["gsm"], row["tissue"]
        tissue_dir = RAW_DIR / tissue
        tissue_dir.mkdir(parents=True, exist_ok=True)
        for url in row["supplementary_files"].split(";"):
            https_url = url.replace("ftp://", "https://")
            fname = https_url.rsplit("/", 1)[-1]
            out_path = tissue_dir / fname
            is_gz = fname.endswith(".gz")
            if out_path.exists() and (not is_gz or _gzip_is_valid(out_path)):
                print(f"  (already have {out_path}, verified, skipping)")
            else:
                if out_path.exists():
                    print(f"  {out_path} exists but failed integrity check -- redownloading")
                    out_path.unlink()
                _download_with_retries(https_url, out_path)
                print(f"  downloaded {out_path} ({out_path.stat().st_size / 1e6:.1f} MB)")
            rows.append({"gsm": gsm, "tissue": tissue, "file": str(out_path),
                         "sha256": hashlib.sha256(out_path.read_bytes()).hexdigest()})

    report = pd.DataFrame(rows)
    report.to_csv(OUT_DIR / "expanded_tissue_downloaded_files_manifest.csv", index=False)
    print(f"\nDownloaded/verified {len(report)} files for {sub['gsm'].nunique()} samples across {sub['tissue'].nunique()} tissues.")
    return report


def build_expanded_pseudobulk() -> pd.DataFrame:
    """Primary-QC-variant pseudobulk only (no full sensitivity battery for
    this exploratory pass -- consistent with amendment 4's exploratory
    status)."""
    import scanpy as sc

    manifest = pd.read_csv(MANIFEST_PATH)
    tissues = all_analogue_tissues()
    sub = manifest[manifest["tissue"].isin(tissues) & ~manifest["is_unknown"]].copy()
    p = QC_VARIANTS[PRIMARY_QC_VARIANT]

    cols = {}
    qc_rows = []
    for _, row in sub.iterrows():
        gsm, tissue, animal_id = row["gsm"], row["tissue"], row["animal_id"]
        adata = load_sample_matrix(RAW_DIR / tissue, gsm)
        adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
        n_raw = adata.n_obs
        mask = (
            (adata.obs["n_genes_by_counts"] >= p["min_genes"])
            & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
            & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
        )
        adata_qc = adata[mask]
        n_final = adata_qc.n_obs
        excluded = n_final < p["min_cells"]
        qc_rows.append({"gsm": gsm, "tissue": tissue, "animal_id": animal_id,
                         "n_cells_raw": n_raw, "n_cells_final": n_final, "excluded_lt_min_cells": excluded})
        print(f"{gsm} ({tissue}, {animal_id}): {n_raw} raw -> {n_final} final" + (" [EXCLUDED]" if excluded else ""))
        if not excluded:
            summed = np.asarray(adata_qc.X.sum(axis=0)).flatten()
            cols[f"{tissue}_{animal_id}"] = pd.Series(summed, index=adata_qc.var_names)

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "expanded_tissue_pseudobulk_qc.csv", index=False)
    pb = pd.DataFrame(cols)
    pb.to_csv(OUT_DIR / f"expanded_tissue_pseudobulk_gene_counts_{PRIMARY_QC_VARIANT}.csv")
    print(f"\nWrote expanded_tissue_pseudobulk_qc.csv, expanded_tissue_pseudobulk_gene_counts_{PRIMARY_QC_VARIANT}.csv "
          f"({pb.shape[0]} genes x {pb.shape[1]} samples)")
    return pb


def run_expanded_tissue_projection() -> pd.DataFrame:
    """factor_role distinguishes Factor1 (this replication's pre-registered
    primary factor throughout) from Factor2 (descriptive/exploratory
    everywhere in this project, per its conditional status in the main
    OSD-457 manuscript) -- NOT a claim that either is 'primary' for this
    expanded pass specifically, just which family each belongs to.
    tissue_analysis_role distinguishes the 9 complete-QC analogues (their
    own BH family per factor) from the 2 secondary/incomplete ones
    (Myeloid_Cerebellum, Skeletal_Stem_Cells -- amendments 4 and 5), which
    are fully reported but excluded from both BH families by construction
    (7/8 animals cannot reach the n=8 family's p<=0.05 threshold)."""
    from statsmodels.stats.multitest import multipletests

    from common.effect_size import welch_stats

    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv(DISCOVERY_LOADINGS, index_col=0)
    pb = pd.read_csv(OUT_DIR / f"expanded_tissue_pseudobulk_gene_counts_{PRIMARY_QC_VARIANT}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()
    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    per_animal_rows = []
    for gse_tissue in all_analogue_tissues():
        osd_tissue = osd457_source_for(gse_tissue)
        tissue_analysis_role = "complete_family" if TISSUE_MAPPING[osd_tissue][gse_tissue] == "complete" else "secondary_incomplete"
        cols = [c for c in pb.columns if c.startswith(f"{gse_tissue}_")]
        if not cols:
            print(f"  WARNING: no pseudobulk columns for {gse_tissue}, skipping (check download/QC).")
            continue
        counts = pb[cols].copy()
        counts.columns = [c[len(gse_tissue) + 1:] for c in cols]
        norm = median_of_ratios_normalize(counts)

        for factor, factor_role in [("Factor1", "primary_factor"), ("Factor2", "descriptive_factor")]:
            loadings = loadings_all.loc[loadings_all["tissue"] == osd_tissue, factor]
            programs = [idx.split("::SEC::", 1)[1] for idx in loadings.index]
            scores, _ = score_frozen_programs(norm, programs, secondary_atlas)
            z = zscore_within_tissue(scores)
            proj = project_frozen_factor1(z, loadings, gse_tissue)
            df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
                animal_meta, left_on="animal_id", right_index=True)
            result = exact_age_stratified_permutation(df_scores)

            sf = df_scores.loc[df_scores["treatment"] == "spaceflight", "factor1_score"]
            ctrl = df_scores.loc[df_scores["treatment"] == "control", "factor1_score"]
            g = welch_stats(sf, ctrl)

            rows.append({
                "osd457_source_tissue": osd_tissue, "gse295428_analogue_tissue": gse_tissue,
                "tissue_analysis_role": tissue_analysis_role, "factor": factor, "factor_role": factor_role,
                "n_animals": result["n_animals"], "n_exact_arrangements": result["n_total_exact_arrangements"],
                "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"],
                "hedges_g_APPROXIMATE_pooled_not_stratified": g["hedges_g"],
                "hedges_g_ci_lo_normal_approx": g["hedges_g_ci_lo"],
                "hedges_g_ci_hi_normal_approx": g["hedges_g_ci_hi"],
                "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
                "two_sided_p": result["two_sided_p"],
            })
            for animal_id, score in proj.items():
                meta = animal_meta.loc[animal_id]
                per_animal_rows.append({
                    "osd457_source_tissue": osd_tissue, "gse295428_analogue_tissue": gse_tissue,
                    "tissue_analysis_role": tissue_analysis_role, "factor": factor, "factor_role": factor_role,
                    "animal_id": animal_id, "treatment": meta["treatment"], "age": meta["age"], "score": score,
                })
            print(f"  {gse_tissue} ({osd_tissue}, {tissue_analysis_role}) {factor}: "
                  f"one-sided p={result['one_sided_p_spaceflight_gt_control']:.4f}, "
                  f"g={g['hedges_g']:.3f}, n={result['n_animals']}")

    df = pd.DataFrame(rows)
    pd.DataFrame(per_animal_rows).to_csv(OUT_DIR / "expanded_tissue_per_animal_scores.csv", index=False)

    # Two SEPARATE 9-complete-analogue BH families -- Factor1 (primary, amendment 4/5)
    # and Factor2 (descriptive/exploratory, amendment 5) -- never pooled into one
    # family, and no post-hoc combined-brain test constructed for either after
    # inspecting the pattern (explicit user instruction).
    df["q_bh_complete_family"] = np.nan
    for factor_role in ["primary_factor", "descriptive_factor"]:
        mask = (df["factor_role"] == factor_role) & (df["tissue_analysis_role"] == "complete_family")
        _, q, _, _ = multipletests(df.loc[mask, "one_sided_p"], method="fdr_bh")
        df.loc[mask, "q_bh_complete_family"] = q

    df.to_csv(OUT_DIR / "expanded_tissue_projection_results.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'expanded_tissue_projection_results.csv'}, expanded_tissue_per_animal_scores.csv")
    print(df.to_string(index=False))
    return df


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "download"
    if stage == "download":
        download_expanded_tissues()
    elif stage == "pseudobulk":
        build_expanded_pseudobulk()
    elif stage == "analyze":
        run_expanded_tissue_projection()
    else:
        raise SystemExit(f"Stage '{stage}' not implemented.")
