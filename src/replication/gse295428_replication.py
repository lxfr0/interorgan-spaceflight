"""Stages 3-6 of the locked GSE295428 Factor 1 replication. Reads
config/gse295428_replication_spec.json as the single source of truth;
does not redefine any design choice already frozen there.

Run stages individually:
    python src/replication/gse295428_replication.py download
    python src/replication/gse295428_replication.py pseudobulk
    python src/replication/gse295428_replication.py score
    python src/replication/gse295428_replication.py test
    python src/replication/gse295428_replication.py sensitivity
    python src/replication/gse295428_replication.py robustness
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

SPEC_PATH = Path("config/gse295428_replication_spec.json")
MANIFEST_PATH = Path("results/gse295428_replication/sample_manifest.csv")
RAW_DIR = Path("data/raw/GSE295428")
OUT_DIR = Path("results/gse295428_replication")


def load_spec() -> dict:
    if not SPEC_PATH.exists():
        raise SystemExit(f"{SPEC_PATH} does not exist -- run Stage 1/2 first (gse295428_metadata_audit.py, then freeze the spec).")
    return json.loads(SPEC_PATH.read_text())


def battery_tissue_samples(manifest: pd.DataFrame, spec: dict) -> pd.DataFrame:
    # Downloads/loads BOTH BAT (primary, per amendment 2) and Liver (secondary,
    # incomplete, per amendment 2) -- the OSD-457 tissue-name convention is
    # translated through tissue_name_mapping to GSE295428's own manifest names
    # (e.g. 'brown_adipose_tissue' -> 'BAT') before filtering.
    name_map = spec["tissue_name_mapping"]
    osd457_tissues = ["brown_adipose_tissue", "Liver"]
    gse_tissues = [name_map[t] for t in osd457_tissues]
    mask = manifest["tissue"].isin(gse_tissues)
    sub = manifest[mask & ~manifest["is_unknown"]].copy()
    expected_n = 8 * len(gse_tissues)
    if len(sub) != expected_n:
        raise SystemExit(f"Expected {expected_n} usable BAT+Liver samples ({gse_tissues}), found {len(sub)} -- check manifest before downloading.")
    return sub


def download_primary_samples(spec: dict | None = None) -> pd.DataFrame:
    """Downloads the BAT (primary) + Liver (secondary) raw 10x files, 16
    samples / 48 files, ~307MB total per a pre-download HEAD-request size
    check -- not the full GSE295428_RAW.tar (3.7GB), which bundles every
    tissue this replication is not using in its primary or secondary
    analyses."""
    spec = spec or load_spec()
    manifest = pd.read_csv(MANIFEST_PATH)
    sub = battery_tissue_samples(manifest, spec)

    rows = []
    for _, row in sub.iterrows():
        gsm = row["gsm"]
        tissue = row["tissue"]
        tissue_dir = RAW_DIR / tissue
        tissue_dir.mkdir(parents=True, exist_ok=True)
        urls = row["supplementary_files"].split(";")
        for url in urls:
            https_url = url.replace("ftp://", "https://")
            fname = https_url.rsplit("/", 1)[-1]
            out_path = tissue_dir / fname
            if out_path.exists():
                print(f"  (already have {out_path}, skipping)")
            else:
                r = requests.get(https_url, timeout=120, stream=True)
                r.raise_for_status()
                with open(out_path, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
                print(f"  downloaded {out_path} ({out_path.stat().st_size / 1e6:.1f} MB)")
            rows.append({"gsm": gsm, "tissue": tissue, "file": str(out_path), "sha256": hashlib.sha256(out_path.read_bytes()).hexdigest()})

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "downloaded_files_manifest.csv", index=False)
    print(f"\nDownloaded/verified {len(report)} files for {sub['gsm'].nunique()} samples.")
    print(f"Wrote {OUT_DIR / 'downloaded_files_manifest.csv'}")
    return report


def load_sample_matrix(tissue_dir: Path, gsm: str) -> "ad.AnnData":
    import anndata as ad
    from scipy.io import mmread

    prefix = next(tissue_dir.glob(f"{gsm}_*matrix.mtx.gz")).name.replace("matrix.mtx.gz", "")
    features = pd.read_csv(tissue_dir / f"{prefix}features.tsv.gz", sep="\t", header=None,
                            names=["ensembl_id", "gene_symbol", "feature_type"])
    barcodes = pd.read_csv(tissue_dir / f"{prefix}barcodes.tsv.gz", sep="\t", header=None, names=["barcode"])
    mat = mmread(tissue_dir / f"{prefix}matrix.mtx.gz").tocsr().T  # genes x cells -> cells x genes

    var = features.set_index("gene_symbol")
    var.index = var.index.where(~var.index.duplicated(keep="first"), var["ensembl_id"])
    obs = pd.DataFrame({"barcode": barcodes["barcode"].values}, index=barcodes["barcode"].values)
    return ad.AnnData(X=mat, obs=obs, var=var)


# QC variants per config/gse295428_replication_spec.json's "qc_protocol" (amendment
# 2, resolved 2026-07-22 after actually running both MT variants against the
# downloaded matrices). The published paper's literal <=5% mitochondrial threshold
# breaks the frozen 8-animal BAT-only primary design (down to 5/8 BAT animals, no
# SoupX ambient-RNA correction implemented here to explain the discrepancy -- see
# spec's soupx_caveat) -- so it is a documented SENSITIVITY variant, not primary.
# GEO's own stated <50% threshold is what actually supports the frozen 8-animal/
# 36-exact-arrangement BAT design and is PRIMARY for this pipeline. All three
# variants share the published paper's feature-count window and minimum-cell
# threshold. DoubletFinder (the paper's actual doublet method) has no Python
# equivalent here; "geo_50pct_mt_primary" and "published_5pct_mt_sensitivity"
# apply no doublet-removal step at all (a stated limitation), and
# "scrublet_sensitivity" is the only variant with any doublet removal, explicitly
# labeled as a scrublet substitution, never merged into the primary path.
QC_VARIANTS = {
    "geo_50pct_mt_primary": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 50.0, "min_cells": 50, "doublet_removal": False},
    "published_5pct_mt_sensitivity": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 5.0, "min_cells": 50, "doublet_removal": False},
    "mt10pct_sensitivity": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 10.0, "min_cells": 50, "doublet_removal": False},
    "mt20pct_sensitivity": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 20.0, "min_cells": 50, "doublet_removal": False},
    "mt30pct_sensitivity": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 30.0, "min_cells": 50, "doublet_removal": False},
    "scrublet_sensitivity": {"min_genes": 200, "max_genes": 2500, "max_pct_mt": 50.0, "min_cells": 50, "doublet_removal": True},
}
PRIMARY_QC_VARIANT = "geo_50pct_mt_primary"
MT_SWEEP_VARIANTS = ["published_5pct_mt_sensitivity", "mt10pct_sensitivity", "mt20pct_sensitivity", "mt30pct_sensitivity", "geo_50pct_mt_primary"]


def build_pseudobulk(spec: dict | None = None, seed: int = 0) -> dict[str, pd.DataFrame]:
    """Stage 3 (expression side). Computes per-cell QC metrics once per
    sample, then applies each of QC_VARIANTS above, producing one pseudobulk
    matrix (summed raw UMI counts over retained cells) per variant. Each
    sample here is already exactly one (mouse, tissue) combination for the
    BAT+Liver battery (no cross-sample technical partitions to combine,
    unlike some other tissues in this deposit split across multiple pools).
    "published_primary" is the frozen primary QC path; the other two are
    named sensitivity analyses, never silently substituted for it."""
    import scanpy as sc

    spec = spec or load_spec()
    manifest = pd.read_csv(MANIFEST_PATH)
    sub = battery_tissue_samples(manifest, spec)
    name_map_inv = {v: k for k, v in spec["tissue_name_mapping"].items()}

    qc_rows = []
    pseudobulk_cols = {variant: {} for variant in QC_VARIANTS}
    for _, row in sub.iterrows():
        gsm, tissue, animal_id = row["gsm"], row["tissue"], row["animal_id"]
        tissue_dir = RAW_DIR / tissue
        adata = load_sample_matrix(tissue_dir, gsm)
        adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
        n_raw = adata.n_obs

        row_result = {
            "gsm": gsm, "tissue": tissue, "tissue_osd457_name": name_map_inv.get(tissue, tissue),
            "animal_id": animal_id, "n_cells_raw": n_raw,
        }
        for variant_name, p in QC_VARIANTS.items():
            qc_mask = (
                (adata.obs["n_genes_by_counts"] >= p["min_genes"])
                & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
                & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
            )
            adata_qc = adata[qc_mask].copy()
            n_qc = adata_qc.n_obs

            n_doublets = 0
            if p["doublet_removal"] and n_qc >= 10:
                try:
                    sc.pp.scrublet(adata_qc, random_state=seed, verbose=False)
                    n_doublets = int(adata_qc.obs["predicted_doublet"].sum())
                    adata_qc = adata_qc[~adata_qc.obs["predicted_doublet"]].copy()
                except Exception as e:
                    print(f"  {gsm} ({tissue}, {animal_id}, {variant_name}): scrublet failed ({e}), proceeding without doublet removal")

            n_final = adata_qc.n_obs
            excluded = n_final < p["min_cells"]
            row_result[f"{variant_name}__n_qc_pass"] = n_qc
            row_result[f"{variant_name}__n_doublets_removed"] = n_doublets
            row_result[f"{variant_name}__n_final"] = n_final
            row_result[f"{variant_name}__excluded_lt_min_cells"] = excluded

            if not excluded:
                summed_arr = np.asarray(adata_qc.X.sum(axis=0)).flatten()
                pseudobulk_cols[variant_name][f"{tissue}_{animal_id}"] = pd.Series(summed_arr, index=adata_qc.var_names)

        qc_rows.append(row_result)
        print(f"{gsm} ({tissue}, {animal_id}): {n_raw} raw cells; "
              + "; ".join(f"{v}={row_result[f'{v}__n_final']} final"
                          + (" [EXCLUDED]" if row_result[f"{v}__excluded_lt_min_cells"] else "")
                          for v in QC_VARIANTS))

    qc_df = pd.DataFrame(qc_rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    qc_df.to_csv(OUT_DIR / "pseudobulk_qc.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'pseudobulk_qc.csv'}")

    pseudobulk_by_variant = {}
    for variant_name, cols in pseudobulk_cols.items():
        pb = pd.DataFrame(cols)
        out_path = OUT_DIR / f"pseudobulk_gene_counts_{variant_name}.csv"
        pb.to_csv(out_path)
        print(f"Wrote {out_path} ({pb.shape[0]} genes x {pb.shape[1]} samples)")
        pseudobulk_by_variant[variant_name] = pb

    for variant_name in QC_VARIANTS:
        n_excluded = int(qc_df[f"{variant_name}__excluded_lt_min_cells"].sum())
        if n_excluded:
            print(f"\n[{variant_name}] {n_excluded} sample(s) excluded for <{QC_VARIANTS[variant_name]['min_cells']} usable cells.")
    return pseudobulk_by_variant


def median_of_ratios_normalize(counts: pd.DataFrame) -> pd.DataFrame:
    """Reused verbatim from src/pipeline/phase2_pathway_scores.py's discovery-side
    normalization (DESeq2-style median-of-ratios size factors + log2(x+1))
    so GSE295428's pseudobulk is processed identically to OSD-457's."""
    nonzero = counts[(counts > 0).all(axis=1)]
    log_counts = np.log(nonzero)
    log_ref = log_counts.mean(axis=1)
    size_factors = np.exp(log_counts.sub(log_ref, axis=0).median(axis=0))
    return np.log2(counts.div(size_factors, axis=1) + 1)


def score_frozen_programs(expr: pd.DataFrame, program_names: list[str], secondary_atlas: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """ssGSEA-scores exactly the frozen program set (by name) against
    secondary_atlas.json's gene sets -- the same gseapy.ssgsea call and
    parameters as phase2_pathway_scores.py's mean_score(), applied only to
    the specific programs the frozen BAT/Liver loadings need, not the full
    36-program atlas. Returns (scores, gene_coverage).

    `expr`'s gene index MUST already be uppercase (mouse pseudobulk symbols
    like 'Sox17' do not match secondary_atlas.json's uppercase 'SOX17'
    convention; this function does not convert case itself so that a
    caller forgetting the conversion fails loudly via the assertions below
    rather than silently scoring near-empty gene sets)."""
    import gseapy

    gene_sets = {name: secondary_atlas[name]["genes"] for name in program_names}
    coverage_rows = []
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in expr.index]
        coverage_rows.append({"program": name, "n_genes_total": len(genes), "n_genes_detected": len(present)})
    coverage = pd.DataFrame(coverage_rows)

    under_5 = coverage[coverage["n_genes_detected"] < 5]
    if not under_5.empty:
        raise AssertionError(
            f"{len(under_5)} of {len(program_names)} frozen pathways have <5 detected genes -- "
            f"refusing to silently drop or proceed:\n{under_5.to_string(index=False)}\n"
            f"(check gene-symbol case: expr.index sample = {list(expr.index[:5])})"
        )

    res = gseapy.ssgsea(data=expr, gene_sets=gene_sets, outdir=None, sample_norm_method="rank", min_size=5, threads=4, no_plot=True)
    scores = res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)

    missing_terms = set(program_names) - set(scores.columns)
    if missing_terms:
        raise AssertionError(f"ssGSEA returned terms not matching all {len(program_names)} frozen pathways -- missing: {missing_terms}")
    extra_terms = set(scores.columns) - set(program_names)
    if extra_terms:
        raise AssertionError(f"ssGSEA returned unexpected extra terms beyond the frozen pathway set: {extra_terms}")

    return scores, coverage


def zscore_within_tissue(df: pd.DataFrame) -> pd.DataFrame:
    return (df - df.mean()) / df.std(ddof=1)


def project_frozen_factor1(z_scores: pd.DataFrame, loadings: pd.Series, program_prefix: str) -> pd.Series:
    """S_i = -sum_j(w_j*z_ij) / sqrt(sum_j(w_j^2)), matching
    config/gse295428_replication_spec.json's primary_projection formula.
    loadings is indexed by '{osd457_tissue}::SEC::{program}'; z_scores
    columns are bare '{program}' names -- matched by stripping the
    '{program_prefix}::SEC::' prefix from each loading's index."""
    w = loadings.copy()
    w.index = [idx.split("::SEC::", 1)[1] for idx in w.index]
    common = [p for p in w.index if p in z_scores.columns]
    if len(common) != len(w):
        missing = set(w.index) - set(common)
        raise AssertionError(
            f"Projection would use only {len(common)} of {len(w)} frozen {program_prefix} loadings -- "
            f"refusing to silently drop features and renormalize over fewer of them. Missing: {missing}"
        )
    w = w.loc[common]
    z = z_scores[common]
    raw = -(z.values @ w.values) / np.sqrt((w.values ** 2).sum())
    return pd.Series(raw, index=z_scores.index)


def rank_score_frozen_programs(expr: pd.DataFrame, program_names: list[str], secondary_atlas: dict) -> pd.DataFrame:
    """Singscore-style rank scoring, matching phase2_pathway_scores.py's
    rank_score() exactly: mean percentile rank (0-1, ascending) of each
    frozen program's detected genes, per sample. Used as the rank-based
    sensitivity alternative to ssGSEA (Stage 6)."""
    ranks = expr.rank(axis=0, method="average") / len(expr)
    scores = {}
    for name in program_names:
        genes = secondary_atlas[name]["genes"]
        present = [g for g in genes if g in ranks.index]
        if len(present) < 5:
            raise AssertionError(f"Rank scoring: frozen pathway '{name}' has <5 detected genes ({len(present)})")
        scores[name] = ranks.loc[present].mean(axis=0)
    return pd.DataFrame(scores)


def compute_scores_for_variant(pb_variant_name: str, method: str = "mean", write_coverage: bool = False) -> pd.DataFrame:
    """Core of Stage 4: loads a named pseudobulk QC variant, uppercases
    gene symbols (fix for the confirmed case-mismatch bug -- see module
    history), normalizes per tissue, scores the frozen 34-program BAT/Liver
    sets via ssGSEA ('mean') or singscore-style rank scoring ('rank'), and
    projects the frozen Factor1 loadings. Returns a long-format scores_df
    (tissue, animal_id, treatment, age, factor1_score) -- does not write
    factor1_mouse_scores.csv itself (the caller decides whether this run is
    the official primary output or a Stage 6 sensitivity variant)."""
    import json as _json

    secondary_atlas = _json.loads(Path("config/secondary_atlas.json").read_text())
    loadings = pd.read_csv("results/state_matrix/experiment8_mofa_loadings.csv", index_col=0)

    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{pb_variant_name}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()

    bat_cols = [c for c in pb.columns if c.startswith("BAT_")]
    liver_cols = [c for c in pb.columns if c.startswith("Liver_")]

    bat_loadings = loadings.loc[loadings["tissue"] == "brown_adipose_tissue", "Factor1"]
    liver_loadings = loadings.loc[loadings["tissue"] == "Liver", "Factor1"]
    bat_programs = [idx.split("::SEC::", 1)[1] for idx in bat_loadings.index]
    liver_programs = [idx.split("::SEC::", 1)[1] for idx in liver_loadings.index]

    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    coverage_all = []
    score_rows = []
    for tissue_name, cols, program_names, tissue_loadings in [
        ("BAT", bat_cols, bat_programs, bat_loadings),
        ("Liver", liver_cols, liver_programs, liver_loadings),
    ]:
        counts = pb[cols]
        counts.columns = [c.split("_", 1)[1] for c in cols]
        norm = median_of_ratios_normalize(counts)
        if method == "mean":
            scores, coverage = score_frozen_programs(norm, program_names, secondary_atlas)
            coverage["tissue"] = tissue_name
            coverage_all.append(coverage)
        elif method == "rank":
            scores = rank_score_frozen_programs(norm, program_names, secondary_atlas)
        else:
            raise ValueError(method)
        z = zscore_within_tissue(scores)
        proj = project_frozen_factor1(z, tissue_loadings, tissue_name)
        for animal_id, s in proj.items():
            meta = animal_meta.loc[animal_id]
            score_rows.append({"tissue": tissue_name, "animal_id": animal_id, "treatment": meta["treatment"], "age": meta["age"], "factor1_score": s})

    if write_coverage and coverage_all:
        pd.concat(coverage_all, ignore_index=True).to_csv(OUT_DIR / "pathway_gene_coverage.csv", index=False)
        print(f"Wrote {OUT_DIR / 'pathway_gene_coverage.csv'}")

    return pd.DataFrame(score_rows)


def run_pathway_scoring_and_projection(spec: dict | None = None) -> pd.DataFrame:
    """Stage 4 + primary projection (feeds Stage 5). Uses ONLY the
    geo_50pct_mt_primary pseudobulk (the frozen primary QC variant),
    ssGSEA ('mean') scoring, and writes the official output files."""
    scores_df = compute_scores_for_variant(PRIMARY_QC_VARIANT, method="mean", write_coverage=True)
    scores_df.to_csv(OUT_DIR / "factor1_mouse_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'factor1_mouse_scores.csv'}")
    for tissue in ["BAT", "Liver"]:
        sub = scores_df[scores_df["tissue"] == tissue].set_index("animal_id")["factor1_score"]
        print(f"\n{tissue} frozen projection (S_i, higher = more flight-like):")
        print(sub.sort_values())
    return scores_df


def _age_stratified_statistic(scores_df: pd.DataFrame, strata: list[dict], combo_choice: tuple | None = None) -> float:
    """Age-adjusted test statistic: the unweighted average, across age
    strata, of (mean(spaceflight) - mean(control)) computed WITHIN each
    stratum -- each age stratum contributes equally regardless of how many
    animals it has. This matters specifically for Liver, where age-3 has
    only 1 control animal (vs. 2 at age-8): a simple pooled difference-of-
    means would let the larger, balanced age-8 stratum dominate and would
    over-weight the single age-3 control animal's idiosyncrasies. If
    `combo_choice` is given (one tuple of chosen-spaceflight animal_ids per
    stratum, in the same order as `strata`), computes the statistic for
    that relabeling instead of the true observed labels."""
    stratum_diffs = []
    for i, s in enumerate(strata):
        if combo_choice is None:
            sf_ids = [a for a in s["animal_ids"] if scores_df.set_index("animal_id").loc[a, "treatment"] == "spaceflight"]
        else:
            sf_ids = list(combo_choice[i])
        ctrl_ids = [a for a in s["animal_ids"] if a not in sf_ids]
        stratum_diffs.append(s["scores"][sf_ids].mean() - s["scores"][ctrl_ids].mean())
    return float(np.mean(stratum_diffs))


def exact_age_stratified_permutation(scores_df: pd.DataFrame) -> dict:
    """Full enumeration (not Monte Carlo) of every age-preserving relabeling
    of spaceflight/control within each age stratum independently, per
    config/gse295428_replication_spec.json's primary_statistical_test.
    scores_df must have columns: animal_id, treatment, age, factor1_score.
    Test statistic is the age-stratified (equal-weight-per-stratum) mean
    difference, not a simple pooled difference-of-means -- see
    _age_stratified_statistic() docstring for why this matters for Liver's
    age-imbalanced 7-animal design specifically. One-sided hypothesis
    (pre-declared, frozen before this data was seen): spaceflight > control.
    p = count(arrangements with a statistic >= observed) / n_total_arrangements
    -- no (b+1)/(B+1) correction, since this is exhaustive enumeration of the
    entire finite reference set, not Monte Carlo sampling of an
    intractably large one."""
    import itertools

    strata = []
    for age, sub in scores_df.groupby("age"):
        animal_ids = sub["animal_id"].tolist()
        n_sf_true = int((sub["treatment"] == "spaceflight").sum())
        combos = list(itertools.combinations(animal_ids, n_sf_true))
        strata.append({"age": age, "animal_ids": animal_ids, "combos": combos, "scores": sub.set_index("animal_id")["factor1_score"]})

    observed_stat = _age_stratified_statistic(scores_df, strata)

    n_total = 1
    for s in strata:
        n_total *= len(s["combos"])

    null_stats = np.array([
        _age_stratified_statistic(scores_df, strata, combo_choice)
        for combo_choice in itertools.product(*[s["combos"] for s in strata])
    ])

    b_one_sided = int(np.sum(null_stats >= observed_stat))
    b_two_sided = int(np.sum(np.abs(null_stats) >= abs(observed_stat)))
    p_one_sided = b_one_sided / n_total
    p_two_sided = b_two_sided / n_total

    # Hedges' g is reported for effect-size context only, computed on the pooled
    # (non-stratified) spaceflight vs. control samples -- it is NOT the basis for
    # the p-value above (the stratified statistic is), and its 95% CI is a
    # normal-approximation (delta-method) interval that is not reliable at this
    # sample size (n=4/arm for BAT; imbalanced and smaller for Liver). It should
    # not be read as "excluding zero" as if it were an exact interval, especially
    # where the exact two-sided p is 0.0556 (i.e., right at the edge non-significant
    # under two-sided testing) -- the two should not be allowed to contradict each
    # other in how they're reported.
    sf = scores_df.loc[scores_df["treatment"] == "spaceflight", "factor1_score"]
    ctrl = scores_df.loc[scores_df["treatment"] == "control", "factor1_score"]
    from common.effect_size import welch_stats
    stats_d = welch_stats(sf, ctrl)

    return {
        "n_animals": len(scores_df), "n_total_exact_arrangements": n_total,
        "observed_age_stratified_mean_diff_spaceflight_minus_control": observed_stat,
        "one_sided_p_spaceflight_gt_control": p_one_sided,
        "two_sided_p": p_two_sided,
        "smallest_achievable_one_sided_p": 1 / n_total,
        "hedges_g_APPROXIMATE_pooled_not_stratified": stats_d["hedges_g"],
        "hedges_g_ci_lo_normal_approx": stats_d["hedges_g_ci_lo"],
        "hedges_g_ci_hi_normal_approx": stats_d["hedges_g_ci_hi"],
        "hedges_g_caveat": "normal-approximation delta-method CI, small n (4/arm for BAT); do not read as excluding zero when the exact two-sided p is not <0.05",
        "n_spaceflight": len(sf), "n_control": len(ctrl),
    }


def run_primary_test() -> pd.DataFrame:
    """Stage 5: BAT is the primary confirmatory endpoint (8 animals, 36
    exact arrangements); Liver is secondary/incomplete (7 animals, 18
    exact arrangements, cannot reach one-sided p<=0.05 by construction)."""
    scores_df = pd.read_csv(OUT_DIR / "factor1_mouse_scores.csv")

    rows = []
    for tissue, role in [("BAT", "PRIMARY"), ("Liver", "SECONDARY_INCOMPLETE")]:
        sub = scores_df[scores_df["tissue"] == tissue]
        result = exact_age_stratified_permutation(sub)
        result["tissue"] = tissue
        result["role"] = role
        rows.append(result)
        print(f"\n{tissue} ({role}): n={result['n_animals']}, {result['n_total_exact_arrangements']} exact arrangements")
        print(f"  observed age-stratified diff (spaceflight - control) = {result['observed_age_stratified_mean_diff_spaceflight_minus_control']:.4f}")
        print(f"  one-sided p (spaceflight > control) = {result['one_sided_p_spaceflight_gt_control']:.4f} (smallest achievable = {result['smallest_achievable_one_sided_p']:.4f})")
        print(f"  two-sided p = {result['two_sided_p']:.4f}")
        print(f"  Hedges' g (APPROXIMATE, pooled not stratified, normal-approx CI) = "
              f"{result['hedges_g_APPROXIMATE_pooled_not_stratified']:.3f} "
              f"[{result['hedges_g_ci_lo_normal_approx']:.3f}, {result['hedges_g_ci_hi_normal_approx']:.3f}]")

    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "primary_exact_test.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'primary_exact_test.csv'}")
    return out


def leave_one_mouse_out(scores_df: pd.DataFrame, tissue: str) -> pd.DataFrame:
    """Drop each animal in turn, rerun the exact age-stratified test on the
    remaining animals, and report how much the result moves -- per the
    frozen spec's interpretation rule that a 'replicated' result must not
    depend on removing any single animal."""
    sub = scores_df[scores_df["tissue"] == tissue]
    rows = []
    for aid in sub["animal_id"]:
        remaining = sub[sub["animal_id"] != aid]
        try:
            result = exact_age_stratified_permutation(remaining)
            rows.append({"tissue": tissue, "left_out_animal": aid, "n_remaining": len(remaining),
                         "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
                         "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"]})
        except Exception as e:
            rows.append({"tissue": tissue, "left_out_animal": aid, "n_remaining": len(remaining), "error": str(e)})
    return pd.DataFrame(rows)


def technical_covariate_correlations(scores_df: pd.DataFrame, qc_df: pd.DataFrame) -> pd.DataFrame:
    """Correlates each animal's frozen Factor1 score against per-sample
    technical covariates (cell yield, library size/total counts, mean
    mitochondrial fraction, batch/pool) to check whether the BAT signal
    tracks a technical confound rather than the flight/control label."""
    manifest = pd.read_csv(MANIFEST_PATH)[["gsm", "tissue", "animal_id", "batch_pool"]]
    qc_prim = qc_df[["gsm", "tissue", "animal_id", "n_cells_raw", f"{PRIMARY_QC_VARIANT}__n_final"]].rename(
        columns={f"{PRIMARY_QC_VARIANT}__n_final": "n_cells_final"})
    merged = scores_df.merge(qc_prim, on=["tissue", "animal_id"]).merge(manifest[["gsm", "batch_pool"]], on="gsm")

    rows = []
    for tissue in ["BAT", "Liver"]:
        sub = merged[merged["tissue"] == tissue]
        for covariate in ["n_cells_raw", "n_cells_final"]:
            r = sub["factor1_score"].corr(sub[covariate])
            rows.append({"tissue": tissue, "covariate": covariate, "pearson_r": r, "n": len(sub)})
        # batch/pool as a categorical: one-way correlation via dummy-coded ANOVA R^2 proxy (Pearson r on pool rank)
        pool_numeric = sub["batch_pool"].str.extract(r"(\d+)").astype(float)[0]
        r = sub["factor1_score"].corr(pool_numeric)
        rows.append({"tissue": tissue, "covariate": "batch_pool_numeric", "pearson_r": r, "n": len(sub)})
    return pd.DataFrame(rows)


def pathway_contribution_analysis(pb_variant_name: str = PRIMARY_QC_VARIANT) -> pd.DataFrame:
    """Per-frozen-pathway contribution to the BAT group difference: for
    each of the 34 programs, the z-scored value's own spaceflight-vs-
    control difference and its signed contribution to the total projection
    (-w_j*mean_diff_j), BH-corrected across the 34-program family, so a
    single dominant pathway (vs. a broadly distributed signal) is visible."""
    import json as _json
    from statsmodels.stats.multitest import multipletests

    secondary_atlas = _json.loads(Path("config/secondary_atlas.json").read_text())
    loadings = pd.read_csv("results/state_matrix/experiment8_mofa_loadings.csv", index_col=0)
    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")["treatment"]

    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{pb_variant_name}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()
    bat_cols = [c for c in pb.columns if c.startswith("BAT_")]
    counts = pb[bat_cols]
    counts.columns = [c.split("_", 1)[1] for c in bat_cols]
    norm = median_of_ratios_normalize(counts)

    bat_loadings = loadings.loc[loadings["tissue"] == "brown_adipose_tissue", "Factor1"]
    bat_programs = [idx.split("::SEC::", 1)[1] for idx in bat_loadings.index]
    scores, _ = score_frozen_programs(norm, bat_programs, secondary_atlas)
    z = zscore_within_tissue(scores)

    treatments = animal_meta.loc[z.index]
    rows = []
    from scipy import stats as sstats
    for program in z.columns:
        sf = z.loc[treatments == "spaceflight", program]
        ctrl = z.loc[treatments == "control", program]
        diff = sf.mean() - ctrl.mean()
        _, p = sstats.ttest_ind(sf, ctrl, equal_var=False)
        w = bat_loadings[f"brown_adipose_tissue::SEC::{program}"]
        rows.append({"program": program, "z_mean_diff_spaceflight_minus_control": diff, "raw_p_welch": p, "frozen_loading": w, "signed_contribution": -w * diff})
    df = pd.DataFrame(rows)
    _, df["q_bh"], _, _ = multipletests(df["raw_p_welch"], method="fdr_bh")
    return df.sort_values("signed_contribution", key=abs, ascending=False)


def run_sensitivity_battery() -> dict:
    """Stage 6: all pre-specified sensitivity analyses from
    config/gse295428_replication_spec.json's sensitivity_analyses_pre_specified,
    run only after Stage 4/5's case-mismatch bug was fixed and verified."""
    qc_df = pd.read_csv(OUT_DIR / "pseudobulk_qc.csv")
    primary_scores = pd.read_csv(OUT_DIR / "factor1_mouse_scores.csv")

    print("=== MT-threshold sweep (5/10/20/30/50%) ===")
    mt_sweep_rows = []
    for variant in MT_SWEEP_VARIANTS:
        scores_df = compute_scores_for_variant(variant, method="mean")
        bat_sub = scores_df[scores_df["tissue"] == "BAT"]
        if bat_sub["animal_id"].nunique() < 8:
            mt_sweep_rows.append({"variant": variant, "n_bat_animals": bat_sub["animal_id"].nunique(), "note": "excluded animal(s), see pseudobulk_qc.csv", "one_sided_p": None})
            print(f"  {variant}: only {bat_sub['animal_id'].nunique()}/8 BAT animals usable, skipping exact test")
            continue
        result = exact_age_stratified_permutation(bat_sub)
        mt_sweep_rows.append({"variant": variant, "n_bat_animals": 8, "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
                               "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"]})
        print(f"  {variant}: BAT one-sided p = {result['one_sided_p_spaceflight_gt_control']:.4f}")
    mt_sweep_df = pd.DataFrame(mt_sweep_rows)

    print("\n=== Scrublet doublet-removal sensitivity ===")
    scrublet_scores = compute_scores_for_variant("scrublet_sensitivity", method="mean")
    scrublet_bat = scrublet_scores[scrublet_scores["tissue"] == "BAT"]
    scrublet_result = exact_age_stratified_permutation(scrublet_bat)
    print(f"  BAT one-sided p = {scrublet_result['one_sided_p_spaceflight_gt_control']:.4f}")

    print("\n=== Rank-based (singscore-style) pathway scoring sensitivity ===")
    rank_scores = compute_scores_for_variant(PRIMARY_QC_VARIANT, method="rank")
    rank_bat = rank_scores[rank_scores["tissue"] == "BAT"]
    rank_liver = rank_scores[rank_scores["tissue"] == "Liver"]
    rank_bat_result = exact_age_stratified_permutation(rank_bat)
    rank_liver_result = exact_age_stratified_permutation(rank_liver)
    print(f"  BAT one-sided p = {rank_bat_result['one_sided_p_spaceflight_gt_control']:.4f}")
    print(f"  Liver one-sided p = {rank_liver_result['one_sided_p_spaceflight_gt_control']:.4f}")

    print("\n=== Leave-one-mouse-out (BAT) ===")
    loo_bat = leave_one_mouse_out(primary_scores, "BAT")
    print(loo_bat.to_string(index=False))

    print("\n=== Technical covariate correlations ===")
    covariate_df = technical_covariate_correlations(primary_scores, qc_df)
    print(covariate_df.to_string(index=False))

    print("\n=== Pathway/tissue contribution analysis (BAT, 34 programs, BH-corrected) ===")
    contribution_df = pathway_contribution_analysis()
    print(contribution_df.head(10).to_string(index=False))

    sensitivity_rows = []
    for _, r in mt_sweep_df.iterrows():
        sensitivity_rows.append({"analysis": "mt_threshold_sweep", "detail": r["variant"], "one_sided_p": r.get("one_sided_p"), "note": r.get("note", "")})
    sensitivity_rows.append({"analysis": "scrublet_doublet_removal", "detail": "BAT", "one_sided_p": scrublet_result["one_sided_p_spaceflight_gt_control"], "note": ""})
    sensitivity_rows.append({"analysis": "rank_based_scoring", "detail": "BAT", "one_sided_p": rank_bat_result["one_sided_p_spaceflight_gt_control"], "note": ""})
    sensitivity_rows.append({"analysis": "rank_based_scoring", "detail": "Liver", "one_sided_p": rank_liver_result["one_sided_p_spaceflight_gt_control"], "note": ""})
    sensitivity_df = pd.DataFrame(sensitivity_rows)
    sensitivity_df.to_csv(OUT_DIR / "sensitivity_tests.csv", index=False)
    loo_bat.to_csv(OUT_DIR / "leave_one_mouse_out_bat.csv", index=False)
    covariate_df.to_csv(OUT_DIR / "technical_covariate_correlations.csv", index=False)
    contribution_df.to_csv(OUT_DIR / "pathway_contribution_bat.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'sensitivity_tests.csv'}, leave_one_mouse_out_bat.csv, technical_covariate_correlations.csv, pathway_contribution_bat.csv")

    return {"mt_sweep": mt_sweep_df, "scrublet": scrublet_result, "rank_bat": rank_bat_result, "rank_liver": rank_liver_result,
            "loo_bat": loo_bat, "covariates": covariate_df, "contribution": contribution_df}


def run_factor_specificity_controls(pb_variant_name: str = PRIMARY_QC_VARIANT) -> pd.DataFrame:
    """Factors 2-5 projected the same way WERE named, in the abstract, in
    the frozen spec's sensitivity_analyses_pre_specified list (item 8:
    "Factors 2-5 projected the same way as specificity controls"); only this
    concrete implementation was written later, after the primary BAT result
    was already known (spec amendment 3) -- this function is not itself an
    unregistered analysis, just a delayed implementation of a registered one.
    Projects Factor2-5 loadings onto BAT/Liver pathway z-scores with the
    identical frozen no-refit formula used for Factor1, then runs the
    identical exact age-stratified permutation test on each.

    IMPORTANT CAVEAT on the "one_sided_p_this_factors_own_direction" column
    below: it reports the one-sided p for the SAME fixed "spaceflight >
    control" hypothesis used for Factor1 -- NOT each factor's actual
    OSD-457-discovery-established direction (Factor4 in particular has an
    OSD-457-native direction of ground-higher, not flight-higher, making
    this column's number for Factor4 read backwards). This was corrected by
    a follow-up script, gse295428_specificity_gate.py, whose
    factor_specificity_discovery_aligned.csv is the authoritative,
    correctly-oriented version of this table; treat this function's output
    (factor_specificity_controls.csv) as superseded for direction/one-sided-p
    purposes, retained only for its two-sided p's and raw observed_stat,
    which do not depend on orientation."""
    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv("results/state_matrix/experiment8_mofa_loadings.csv", index_col=0)
    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{pb_variant_name}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()
    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    for tissue_name, osd_name, prefix in [("BAT", "brown_adipose_tissue", "BAT_"), ("Liver", "Liver", "Liver_")]:
        cols = [c for c in pb.columns if c.startswith(prefix)]
        counts = pb[cols].copy()
        counts.columns = [c.split("_", 1)[1] for c in cols]
        norm = median_of_ratios_normalize(counts)
        for factor in ["Factor1", "Factor2", "Factor3", "Factor4", "Factor5"]:
            loadings = loadings_all.loc[loadings_all["tissue"] == osd_name, factor]
            programs = [idx.split("::SEC::", 1)[1] for idx in loadings.index]
            scores, _ = score_frozen_programs(norm, programs, secondary_atlas)
            z = zscore_within_tissue(scores)
            proj = project_frozen_factor1(z, loadings, tissue_name)
            df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
                animal_meta, left_on="animal_id", right_index=True)
            result = exact_age_stratified_permutation(df_scores)
            rows.append({
                "tissue": tissue_name, "factor": factor,
                "one_sided_p_this_factors_own_direction": result["one_sided_p_spaceflight_gt_control"],
                "two_sided_p": result["two_sided_p"],
                "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"],
            })
            print(f"  {tissue_name} {factor}: two-sided p = {result['two_sided_p']:.4f} "
                  f"(one-sided, this factor's own direction = {result['one_sided_p_spaceflight_gt_control']:.4f})")
    return pd.DataFrame(rows)


def leave_one_pathway_out_bat(pb_variant_name: str = PRIMARY_QC_VARIANT) -> pd.DataFrame:
    """NOT pre-registered; added post-hoc (amendment 3) after
    pathway_contribution_bat.csv showed a broadly distributed signal, with
    eight of the 34 programs individually surviving BH correction (Apoptosis
    q=0.00088; DNA Repair q=0.0147; Oxidative Phosphorylation, Mitochondrial
    FA Beta-Oxidation, and Fatty Acid Metabolism q=0.0222 each; ROS Pathway
    and Circadian Clock q=0.0304 each; BMAL1:CLOCK circadian gene expression
    q=0.0266 -- an earlier version of this docstring incorrectly said only
    Apoptosis survives). Recomputes the full 34->33-feature BAT projection
    and exact test with each program dropped in turn (loadings renormalized
    over the remaining 33), to check whether the primary p=0.0278 result
    depends on any single program -- in particular REACTOME Apoptosis, the
    largest individual (BH q=0.00088) contributor."""
    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv("results/state_matrix/experiment8_mofa_loadings.csv", index_col=0)
    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{pb_variant_name}.csv", index_col=0)
    pb.index = pb.index.str.upper()
    pb = pb.groupby(pb.index).sum()
    bat_cols = [c for c in pb.columns if c.startswith("BAT_")]
    counts = pb[bat_cols].copy()
    counts.columns = [c.split("_", 1)[1] for c in bat_cols]
    norm = median_of_ratios_normalize(counts)

    bat_loadings = loadings_all.loc[loadings_all["tissue"] == "brown_adipose_tissue", "Factor1"]
    bat_programs = [idx.split("::SEC::", 1)[1] for idx in bat_loadings.index]
    scores, _ = score_frozen_programs(norm, bat_programs, secondary_atlas)
    z = zscore_within_tissue(scores)

    manifest = pd.read_csv(MANIFEST_PATH)
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    for dropped_program in bat_programs:
        remaining_loadings = bat_loadings.drop(f"brown_adipose_tissue::SEC::{dropped_program}")
        proj = project_frozen_factor1(z, remaining_loadings, "BAT")
        df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
            animal_meta, left_on="animal_id", right_index=True)
        result = exact_age_stratified_permutation(df_scores)
        rows.append({
            "dropped_program": dropped_program, "n_remaining_features": len(remaining_loadings),
            "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
            "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"],
        })
    df = pd.DataFrame(rows).sort_values("one_sided_p", ascending=False)
    print(df.to_string(index=False))
    return df


def compute_technical_covariates_primary(spec: dict | None = None) -> pd.DataFrame:
    """Recomputes, directly from the already-downloaded raw matrices, the
    per-sample mean genes/cell and mean %mitochondrial among cells RETAINED
    under the primary QC variant (not previously saved anywhere -- only the
    QC pass/fail counts were). Total UMI/final and n_cells_raw/final are
    already available from pseudobulk_gene_counts_*.csv and
    pseudobulk_qc.csv and are not recomputed here."""
    import scanpy as sc

    spec = spec or load_spec()
    manifest = pd.read_csv(MANIFEST_PATH)
    sub = battery_tissue_samples(manifest, spec)
    p = QC_VARIANTS[PRIMARY_QC_VARIANT]

    rows = []
    for _, row in sub.iterrows():
        gsm, tissue, animal_id = row["gsm"], row["tissue"], row["animal_id"]
        adata = load_sample_matrix(RAW_DIR / tissue, gsm)
        adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
        mask = (
            (adata.obs["n_genes_by_counts"] >= p["min_genes"])
            & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
            & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
        )
        adata_qc = adata[mask]
        if adata_qc.n_obs == 0:
            rows.append({"gsm": gsm, "tissue": tissue, "animal_id": animal_id,
                         "mean_genes_per_cell_final": np.nan, "mean_pct_mt_final": np.nan})
            continue
        rows.append({
            "gsm": gsm, "tissue": tissue, "animal_id": animal_id,
            "mean_genes_per_cell_final": float(adata_qc.obs["n_genes_by_counts"].mean()),
            "mean_pct_mt_final": float(adata_qc.obs["pct_counts_mt"].mean()),
        })
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "technical_covariates_primary.csv", index=False)
    print(f"Wrote {OUT_DIR / 'technical_covariates_primary.csv'}")
    return df


def technical_covariate_full_analysis(scores_df: pd.DataFrame, qc_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extends the original cell-yield-only check with total UMI (final,
    post-QC) and the newly computed genes/cell and %mitochondrial (final),
    then residualizes the frozen BAT Factor1 score against the single
    strongest confound (n_cells_final, r=0.88 in the original check) via
    ordinary least squares, and reruns the exact age-stratified permutation
    test on the residualized score. A joint multi-covariate regression is
    NOT attempted: at n=8 BAT animals, regressing on all 5 candidate
    covariates simultaneously would leave only 2 residual degrees of
    freedom and produce an unstable, near-saturated fit -- reported
    correlations for all 5 covariates individually instead, and a single-
    covariate residualization for the dominant one, which is the most this
    sample size can support without over-fitting."""
    tech_df = compute_technical_covariates_primary()
    manifest = pd.read_csv(MANIFEST_PATH)[["gsm", "tissue", "animal_id", "batch_pool"]]
    qc_prim = qc_df[["gsm", "tissue", "animal_id", "n_cells_raw", f"{PRIMARY_QC_VARIANT}__n_final"]].rename(
        columns={f"{PRIMARY_QC_VARIANT}__n_final": "n_cells_final"})
    pb = pd.read_csv(OUT_DIR / f"pseudobulk_gene_counts_{PRIMARY_QC_VARIANT}.csv", index_col=0)
    total_umi = pb.sum(axis=0).rename("total_umi_final").reset_index().rename(columns={"index": "sample_col"})
    total_umi["tissue"] = total_umi["sample_col"].str.split("_", n=1).str[0]
    total_umi["animal_id"] = total_umi["sample_col"].str.split("_", n=1).str[1]

    merged = (scores_df.merge(qc_prim, on=["tissue", "animal_id"])
              .merge(manifest[["gsm", "batch_pool"]], on="gsm")
              .merge(tech_df[["gsm", "mean_genes_per_cell_final", "mean_pct_mt_final"]], on="gsm")
              .merge(total_umi[["tissue", "animal_id", "total_umi_final"]], on=["tissue", "animal_id"]))

    covariates = ["n_cells_raw", "n_cells_final", "total_umi_final", "mean_genes_per_cell_final", "mean_pct_mt_final"]
    corr_rows = []
    for tissue in ["BAT", "Liver"]:
        sub = merged[merged["tissue"] == tissue]
        for cov in covariates:
            r = sub["factor1_score"].corr(sub[cov])
            corr_rows.append({"tissue": tissue, "covariate": cov, "pearson_r": r, "n": len(sub)})
        pool_numeric = sub["batch_pool"].str.extract(r"(\d+)").astype(float)[0]
        r = sub["factor1_score"].corr(pool_numeric)
        corr_rows.append({"tissue": tissue, "covariate": "batch_pool_numeric", "pearson_r": r, "n": len(sub)})
    corr_df = pd.DataFrame(corr_rows)

    # Residualize BAT's factor1_score against its single strongest confound (n_cells_final).
    bat = merged[merged["tissue"] == "BAT"].copy()
    from numpy.polynomial import polynomial as P
    x = bat["n_cells_final"].values.astype(float)
    y = bat["factor1_score"].values.astype(float)
    slope, intercept = np.polyfit(x, y, 1)
    bat["factor1_score_residual_vs_n_cells_final"] = y - (slope * x + intercept)

    adj_scores = bat[["animal_id", "treatment", "age", "factor1_score_residual_vs_n_cells_final"]].rename(
        columns={"factor1_score_residual_vs_n_cells_final": "factor1_score"})
    adj_result = exact_age_stratified_permutation(adj_scores)
    adj_row = pd.DataFrame([{
        "tissue": "BAT", "adjustment": "residualized_vs_n_cells_final",
        "ols_slope": slope, "one_sided_p": adj_result["one_sided_p_spaceflight_gt_control"],
        "two_sided_p": adj_result["two_sided_p"],
        "observed_stat": adj_result["observed_age_stratified_mean_diff_spaceflight_minus_control"],
    }])
    print("Extended technical covariate correlations:")
    print(corr_df.to_string(index=False))
    print("\nBAT score residualized against n_cells_final, retested:")
    print(adj_row.to_string(index=False))
    return corr_df, adj_row


def build_downsampled_pseudobulk_iteration(qc_adata: dict, target_n_cells: int, seed: int) -> pd.DataFrame:
    """One equal-cell-count resample: draws `target_n_cells` cells without
    replacement (seeded) from each already-QC-filtered sample's AnnData and
    sums counts into one pseudobulk column per sample. qc_adata keys are
    '{tissue}_{animal_id}'."""
    rng = np.random.default_rng(seed)
    cols = {}
    for key, adata_qc in qc_adata.items():
        n = adata_qc.n_obs
        if n < target_n_cells:
            raise AssertionError(f"{key} has only {n} cells, below target {target_n_cells}")
        idx = rng.choice(n, size=target_n_cells, replace=False)
        summed = np.asarray(adata_qc.X[idx].sum(axis=0)).flatten()
        cols[key] = pd.Series(summed, index=adata_qc.var_names)
    return pd.DataFrame(cols)


def run_equal_cell_downsampling(tissue: str = "BAT", n_seeds: int = 300, target_n_cells: int | None = None) -> tuple[pd.DataFrame, int]:
    """NOT pre-registered; added post-hoc (amendment 3) to directly test
    whether the BAT result depends on the observed cell-yield difference
    between spaceflight and control animals (Factor1 score vs n_cells_final,
    r=0.88). Equalizes every sample to the same number of QC-passing cells
    (the minimum available across all usable samples for this tissue, unless
    overridden) across many random subsamples, rebuilding the full
    pseudobulk -> normalize -> score -> project -> exact-test pipeline each
    time. n_seeds=300 (not the 500-1000 suggested) is a deliberate runtime
    tradeoff -- gseapy ssgsea reruns per seed are the bottleneck; this is
    stated explicitly rather than silently substituted."""
    import scanpy as sc

    spec = load_spec()
    manifest = pd.read_csv(MANIFEST_PATH)
    sub = battery_tissue_samples(manifest, spec)
    sub = sub[sub["tissue"] == tissue]
    p = QC_VARIANTS[PRIMARY_QC_VARIANT]

    qc_adata = {}
    for _, row in sub.iterrows():
        gsm, animal_id = row["gsm"], row["animal_id"]
        adata = load_sample_matrix(RAW_DIR / tissue, gsm)
        adata.var["mt"] = adata.var.index.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
        mask = (
            (adata.obs["n_genes_by_counts"] >= p["min_genes"])
            & (adata.obs["n_genes_by_counts"] <= p["max_genes"])
            & (adata.obs["pct_counts_mt"] <= p["max_pct_mt"])
        )
        adata_qc = adata[mask].copy()
        if adata_qc.n_obs == 0:
            print(f"  {gsm} ({tissue}, {animal_id}): 0 cells pass primary QC, excluded from downsampling (known dead sample)")
            continue
        qc_adata[f"{tissue}_{animal_id}"] = adata_qc

    n_avail = {k: v.n_obs for k, v in qc_adata.items()}
    if target_n_cells is None:
        target_n_cells = min(n_avail.values())
    print(f"{tissue}: downsampling every sample to {target_n_cells} cells each seed "
          f"(min available = {min(n_avail.values())}); per-sample availability: {n_avail}")

    secondary_atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    loadings_all = pd.read_csv("results/state_matrix/experiment8_mofa_loadings.csv", index_col=0)
    osd_name = {"BAT": "brown_adipose_tissue", "Liver": "Liver"}[tissue]
    factor1_loadings = loadings_all.loc[loadings_all["tissue"] == osd_name, "Factor1"]
    programs = [idx.split("::SEC::", 1)[1] for idx in factor1_loadings.index]
    animal_meta = manifest.drop_duplicates("animal_id").set_index("animal_id")[["treatment", "age"]]

    rows = []
    for seed in range(n_seeds):
        pb = build_downsampled_pseudobulk_iteration(qc_adata, target_n_cells, seed)
        pb.index = pb.index.str.upper()
        pb = pb.groupby(pb.index).sum()
        counts = pb.copy()
        counts.columns = [c.split("_", 1)[1] for c in pb.columns]
        norm = median_of_ratios_normalize(counts)
        scores, _ = score_frozen_programs(norm, programs, secondary_atlas)
        z = zscore_within_tissue(scores)
        proj = project_frozen_factor1(z, factor1_loadings, tissue)
        df_scores = pd.DataFrame({"animal_id": proj.index, "factor1_score": proj.values}).merge(
            animal_meta, left_on="animal_id", right_index=True)
        result = exact_age_stratified_permutation(df_scores)
        rows.append({"seed": seed, "one_sided_p": result["one_sided_p_spaceflight_gt_control"],
                     "observed_stat": result["observed_age_stratified_mean_diff_spaceflight_minus_control"]})
        if seed % 50 == 0:
            print(f"  seed {seed}: one-sided p = {result['one_sided_p_spaceflight_gt_control']:.4f}")

    df = pd.DataFrame(rows)
    return df, target_n_cells


def run_confirmatory_robustness_battery() -> dict:
    """Post-hoc (NOT pre-registered) confirmatory robustness checks added
    after the primary BAT result (p=0.0278) was already known -- amendment 3
    to config/gse295428_replication_spec.json. Distinct from Stage 6's
    pre-specified sensitivity battery. Covers: (1) equal-cell downsampling,
    (2) technical-covariate residualization, (3) Factor2-5 specificity
    controls, (4) leave-one-pathway-out."""
    qc_df = pd.read_csv(OUT_DIR / "pseudobulk_qc.csv")
    primary_scores = pd.read_csv(OUT_DIR / "factor1_mouse_scores.csv")

    print("=== Equal-cell downsampling (BAT) ===")
    downsample_bat, target_n = run_equal_cell_downsampling("BAT", n_seeds=300)
    downsample_bat.to_csv(OUT_DIR / "downsampling_equal_cell_bat.csv", index=False)
    frac_sig = (downsample_bat["one_sided_p"] <= 0.05).mean()
    frac_pos_dir = (downsample_bat["observed_stat"] > 0).mean()
    print(f"  target_n_cells={target_n}; median p={downsample_bat['one_sided_p'].median():.4f}; "
          f"{frac_sig:.1%} of {len(downsample_bat)} seeds reach p<=0.05; "
          f"{frac_pos_dir:.1%} preserve the spaceflight>control direction")

    print("\n=== Technical covariate full analysis + residualized retest (BAT/Liver) ===")
    covariate_full_df, adj_row = technical_covariate_full_analysis(primary_scores, qc_df)
    covariate_full_df.to_csv(OUT_DIR / "technical_covariate_correlations_extended.csv", index=False)
    adj_row.to_csv(OUT_DIR / "bat_score_residualized_vs_cell_yield_retest.csv", index=False)

    print("\n=== Factor2-5 specificity controls (BAT/Liver) ===")
    specificity_df = run_factor_specificity_controls()
    specificity_df.to_csv(OUT_DIR / "factor_specificity_controls.csv", index=False)

    print("\n=== Leave-one-pathway-out (BAT) ===")
    lopo_df = leave_one_pathway_out_bat()
    lopo_df.to_csv(OUT_DIR / "leave_one_pathway_out_bat.csv", index=False)

    print(f"\nWrote downsampling_equal_cell_bat.csv, technical_covariate_correlations_extended.csv, "
          f"bat_score_residualized_vs_cell_yield_retest.csv, factor_specificity_controls.csv, "
          f"leave_one_pathway_out_bat.csv")
    return {"downsampling": downsample_bat, "target_n_cells": target_n, "covariates_extended": covariate_full_df,
            "adjusted_retest": adj_row, "specificity": specificity_df, "leave_one_pathway_out": lopo_df}


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "download"
    if stage == "download":
        download_primary_samples()
    elif stage == "pseudobulk":
        build_pseudobulk()
    elif stage == "score":
        run_pathway_scoring_and_projection()
    elif stage == "test":
        run_primary_test()
    elif stage == "sensitivity":
        run_sensitivity_battery()
    elif stage == "robustness":
        run_confirmatory_robustness_battery()
    else:
        raise SystemExit(f"Stage '{stage}' not implemented yet.")
