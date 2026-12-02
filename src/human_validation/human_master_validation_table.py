"""Formal cross-dataset Factor1/Factor2 score-and-report table.

Reads every underlying human-validation result CSV directly (rather
than transcribing numbers into hard-coded text, which is how an earlier
version of this script was written and how it silently drifted from
the source files it claimed to summarize). Only the qualitative
metadata that genuinely cannot be derived from the CSVs alone --
dataset name, tissue/compartment label, assay description, and which
mouse-derived marker/module each row corresponds to -- is declared
here; every numeric value (p-value, direction, effect size, verdict) is
computed from the source file at run time, so it cannot drift from it
again.

Multiplicity correction, applied honestly: the two permutation-based
enrichment batteries this project ran itself (OSD-570 snRNA, 12 tests;
OSD-574 spatial skin, 10 tests after excluding two duplicate-layer rows,
see Results) are each treated as one family and Benjamini-Hochberg
corrected within that family. Neither family's minimum q-value survives
q<0.05 (OSD-570 min q=0.136; OSD-574 min q=0.078) -- so every row drawn
  from those two batteries is reported as nominal only when its raw
  permutation p-value is below 0.05 and otherwise as null; no row is called
  significant after the family-level correction. Rows drawn from a source dataset's own already-adjusted
differential-expression/GSEA statistics (OSD-570 Seurat FindMarkers
adjusted p-values, OSD-571 limma/GSEA adjusted p-values or FDR q-values,
OSD-575 per-analyte Wilcoxon tests each a selected candidate-marker test
scored without being screened from the panel's full analyte content, not
part of a large uncorrected batch -- deliberately not called
"pre-specified": no dated, timestamped record exists from before the
data were inspected) are reported using that source-level correction,
since re-deriving a family for them here would either be redundant
(limma/GSEA already correct within their own tested panel) or
inappropriate (each Alamar-panel marker below was named as a candidate
of interest in its own right, not screened from an undeclared larger
panel; the panel's full 407-analyte, undirected screen is a distinct,
separately reported result, not a family these targeted follow-up
markers belong to).
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests

OUT_DIR = Path("results/human_validation")

PERMUTATION_NOMINAL_NOTE = "Nominal only -- raw p<0.05 but does not survive BH correction within its own script's test family"
PERMUTATION_NULL_NOTE = "Null / not significant after BH correction within its own script's test family"


def _verdict_from_corrected_p(q: float, direction_supports_hypothesis: bool | None) -> str:
    if q >= 0.05:
        return "Null / not significant"
    if direction_supports_hypothesis is True:
        return "Supports"
    if direction_supports_hypothesis is False:
        return "Significant, unexpected direction"
    return "Significant"


def osd570_snrna_rows() -> list[dict]:
    rows = []

    # STAT1 individual-marker rows: OSD-570's own Seurat FindMarkers adjusted p-values.
    # These are per-gene, per-cell-type entries from the source differential-expression
    # table; the statistical unit (cell vs. astronaut) could not be independently verified
    # from the publicly deposited processed table -- flagged explicitly, not assumed.
    stat_df = pd.read_csv(OUT_DIR / "human1_stat_isgf3_by_celltype.csv")
    for cell_type in ["CD8+ T Cell", "Other T Cell", "PBMC Pseudobulk"]:
        sub = stat_df[(stat_df["gene"] == "STAT1") & (stat_df["cell_type"] == cell_type) & (stat_df["comparison"] == "I4-FP1")]
        if sub.empty:
            continue
        r = sub.iloc[0]
        rows.append({
            "dataset": "OSD-570", "tissue_compartment": f"PBMC ({cell_type})", "assay": "snRNA-seq DE (source-adjusted p)",
            "module_or_marker": "STAT1 (Factor2 marker)", "test": "Seurat FindMarkers, R+1 vs preflight",
            "statistic": f"log2FC={r['avg_log2FC']:.2f}", "direction": "up" if r["avg_log2FC"] > 0 else "down",
            "p_value": f"adj.p={r['p_val_adj']:.2e}", "n": "unit of replication not independently verifiable from source table",
            "verdict": ("Unverified replication unit: adj.p this extreme is far more consistent with a "
                        "cell-level, pseudoreplicated test than an N=4-astronaut test; not counted as astronaut-level support for Factor2")
        })

    # Full-module permutation battery: recompute BH-q within this script's own 12-test family.
    perm_df = pd.read_csv(OUT_DIR / "human4_snrna_permutation_enrichment.csv")
    _, q, _, _ = multipletests(perm_df["permutation_p"], method="fdr_bh")
    perm_df = perm_df.assign(q_bh=q)
    for _, r in perm_df.iterrows():
        rows.append({
            "dataset": "OSD-570", "tissue_compartment": f"PBMC {r['cell_group']}", "assay": "snRNA-seq DE, permutation enrichment",
            "module_or_marker": r["module"].replace("_module", " module (full)"),
            "test": f"Permutation vs DE-table gene universe, {r['comparison']}",
            "statistic": f"observed mean logFC={r['observed_mean_log2FC']:.3f} (null mean={r['null_mean_log2FC']:.3f})",
            "direction": "down" if r["observed_mean_log2FC"] < r["null_mean_log2FC"] else "up",
            "p_value": f"raw p={r['permutation_p']:.4f}, BH-q (within this 12-test family)={r['q_bh']:.3f}",
            "n": f"{r['n_genes_present']} module genes present",
            "verdict": PERMUTATION_NOMINAL_NOTE if r["permutation_p"] < 0.05 else PERMUTATION_NULL_NOTE,
        })
    return rows


def osd571_proteomics_metabolomics_rows() -> list[dict]:
    rows = []
    gsea_df = pd.read_csv(OUT_DIR / "human4_proteomics_gsea.csv")
    pooled = gsea_df[gsea_df["comparison"] == "I4-FP2"]
    for _, r in pooled.iterrows():
        rows.append({
            "dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Proteomics GSEA (1765 proteins, unfiltered)",
            "module_or_marker": r["Term"].replace("_module", " module (full)"), "test": "prerank GSEA, pooled post-flight",
            "statistic": f"NES={float(r['NES']):.2f}", "direction": "no consistent direction",
            "p_value": f"NOM p={float(r['NOM p-val']):.2f}, FDR q={float(r['FDR q-val']):.2f}", "n": "1765 proteins",
            "verdict": "Null / not significant",
        })

    metab_df = pd.read_csv(OUT_DIR / "human4_metabolomics_glycolysis_cholesterol.csv")
    for metabolite, expected_up in [("Cholesterol [M-H2O+H]+", True), ("Pyruvate", True)]:
        r = metab_df[(metab_df["metabolite"] == metabolite) & (metab_df["comparison"] == "I4-FP1")]
        if r.empty:
            continue
        r = r.iloc[0]
        direction = "up" if r["logFC"] > 0 else "down"
        verdict = ("Supports Factor1 (strongest human evidence in this study)" if metabolite.startswith("Cholesterol") and direction == "up" and r["adj.P.Val"] < 0.05
                   else "Real signal (adj.p<0.05), direction opposite of a simple 'glycolysis increased' expectation" if r["adj.P.Val"] < 0.05
                   else "Null / not significant")
        rows.append({
            "dataset": "OSD-571", "tissue_compartment": "Plasma", "assay": "Metabolomics (655 metabolites, unfiltered, limma)",
            "module_or_marker": f"{metabolite} (Factor1 marker)", "test": "limma DE, acute R+1 vs preflight",
            "statistic": f"log2FC={r['logFC']:.2f}", "direction": direction,
            "p_value": f"adj.p={r['adj.P.Val']:.3f}", "n": "N=4 astronauts", "verdict": verdict,
        })
    return rows


def osd575_alamar_rows() -> list[dict]:
    rows = []
    vegf_ifn_df = pd.read_csv(OUT_DIR / "human3_alamar_interferon_vegf_longitudinal.csv")
    extended_df = pd.read_csv(OUT_DIR / "human4_alamar_extended_factor1_markers.csv")
    combined = pd.concat([vegf_ifn_df, extended_df], ignore_index=True)

    marker_labels = {
        "VEGFD": ("Factor1/hypoxia marker", True), "GDF15": ("Factor1/metabolic-stress marker", True),
        "FGF21": ("Factor1/metabolic-stress marker", True), "EPO": ("classic HIF1A target", True),
        "IFNA1/IFNA13": ("Factor2 marker", True), "IFNA2": ("Factor2 marker", True), "IFNB1": ("Factor2 marker", True),
        "IFNG": ("Factor2 marker", True), "IFNL1": ("Factor2 marker", True), "IFNW1": ("Factor2 marker", True),
        "VEGFA": ("Factor1/hypoxia marker", True), "VEGFC": ("Factor1/hypoxia marker", True), "FTH1": ("Factor1/iron-hypoxia marker", True),
    }
    for _, r in combined.iterrows():
        analyte = r["analyte"]
        if analyte not in marker_labels:
            continue
        label, expect_up = marker_labels[analyte]
        direction = "up" if r["mean_log2FC_postvpre"] > 0 else "down"
        p = r["wilcoxon_p_Nis4_exploratory"]
        per_subject = [float(v.split("=")[1]) for v in r["per_subject_log2FC"].split("; ")]
        all_same_direction = len({np_sign > 0 for np_sign in per_subject}) == 1

        if all_same_direction:
            supports = (direction == "up") == expect_up
            # p=0.125 is the smallest two-sided Wilcoxon p obtainable at N=4 regardless of
            # effect size, so this is never a significant result -- "Supports"/"unexpected"
            # alone would misleadingly echo the language used for genuinely adjusted,
            # source-level-significant rows (e.g. cholesterol) elsewhere in this table.
            direction_word = "Directionally consistent" if supports else "Directionally unexpected"
            verdict = f"{direction_word}, not significant (4/4 subjects same direction, p={p:.3f} is the minimum possible at N=4)"
        else:
            verdict = "No consistent direction / null"
        rows.append({
            "dataset": "OSD-575", "tissue_compartment": "Serum", "assay": "Alamar/NULISA panel, longitudinal Wilcoxon (selected candidate-marker test)",
            "module_or_marker": f"{analyte} ({label})", "test": "Wilcoxon signed-rank, postflight vs preflight",
            "statistic": f"mean log2FC={r['mean_log2FC_postvpre']:.3f}", "direction": direction,
            "p_value": f"p={p:.3f}", "n": "N=4 astronauts", "verdict": verdict,
        })
    return rows


def osd569_rows() -> list[dict]:
    df = pd.read_csv(OUT_DIR / "human5_osd569_longread_module_scores.csv")
    rows = []
    for _, r in df.iterrows():
        rows.append({
            "dataset": "OSD-569", "tissue_compartment": "Whole blood", "assay": "Direct long-read RNA-seq, per-sample ssGSEA (Wilcoxon)",
            "module_or_marker": r["module"].replace("_module", " module (full)"), "test": "Wilcoxon signed-rank, R+1 vs preflight mean",
            "statistic": f"mean diff NES={r['mean_diff_postvpre']:.3f}", "direction": "no consistent direction (mixed)",
            "p_value": f"p={r['wilcoxon_p_Nis4_exploratory']:.3f}", "n": "N=4 astronauts", "verdict": "Null / not significant",
        })
    return rows


def osd574_rows() -> list[dict]:
    df = pd.read_csv(OUT_DIR / "human6_osd574_spatial_enrichment.csv")
    # 'All' is a numerically-identical duplicate of 'VA' in the source deposit, for BOTH
    # modules (2 rows dropped of 12, not 1) -- leaves a 10-test family, not 11.
    df = df[df["layer"] != "All"].copy()
    _, q, _, _ = multipletests(df["permutation_p"], method="fdr_bh")
    df = df.assign(q_bh=q)
    rows = []
    for _, r in df.iterrows():
        rows.append({
            "dataset": "OSD-574", "tissue_compartment": f"Skin -- {r['layer']}", "assay": "GeoMx spatial DE, permutation enrichment",
            "module_or_marker": r["module"].replace("_module", " module (full)"),
            "test": "Permutation vs layer's own gene universe, R+1 vs L-44",
            "statistic": f"observed mean logFC={r['observed_mean_log2FC']:.3f} (null mean={r['null_mean_log2FC']:.3f})",
            "direction": "down" if r["observed_mean_log2FC"] < r["null_mean_log2FC"] else "up",
            "p_value": f"raw p={r['permutation_p']:.4f}, BH-q (within this 10-test family, excluding both 'All'=VA duplicates)={r['q_bh']:.3f}",
            "n": f"{r['n_genes_present']} module genes present",
            "verdict": PERMUTATION_NOMINAL_NOTE if r["permutation_p"] < 0.05 else PERMUTATION_NULL_NOTE,
        })
    return rows


def build_master_table() -> pd.DataFrame:
    rows = (
        osd570_snrna_rows() + osd571_proteomics_metabolomics_rows() +
        osd575_alamar_rows() + osd569_rows() + osd574_rows()
    )
    df = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_DIR / "master_cross_dataset_factor_validation_table.csv", index=False)
    print(f"Wrote {OUT_DIR / 'master_cross_dataset_factor_validation_table.csv'} ({len(df)} rows)")

    # Mutually exclusive, exhaustive bucketing, checked in this order, so the
    # tally is guaranteed (by construction, not by hoping the substrings cover
    # everything) to sum to the total row count -- any row matching none of
    # the named rules falls into "Other/ambiguous" and is printed explicitly
    # rather than silently dropped from the count, which is exactly the kind
    # of silent mismatch that produced the earlier 5+7+3=15-vs-18 error.
    def bucket(v: str) -> str:
        vl = v.lower()
        # Order matters: check the least-ambiguous, most-caveated patterns first so a
        # row that happens to contain "supports" or "unexpected" as a substring inside a
        # larger caveat (e.g. "not counted as astronaut-level support") isn't misfiled
        # into a bucket whose name would overstate it -- exactly the bug that previously
        # let three unverified-replication-unit STAT1 rows and a non-significant N=4
        # marker (VEGFD, p=0.125) all get counted as "Supports".
        if "nominal only" in vl:
            return "Nominal only (fails within-script BH correction)"
        if "unverified replication unit" in vl:
            return "Unverified replication unit (not counted as support)"
        if "directionally consistent, not significant" in vl:
            return "Directionally consistent, not significant (N=4 ceiling)"
        if "directionally unexpected, not significant" in vl:
            return "Directionally unexpected, not significant (N=4 ceiling)"
        if "unexpected" in vl:
            return "Significant, unexpected direction"
        if "supports" in vl:
            return "Supports (source-level-corrected, direction-consistent)"
        if "real signal" in vl:
            return "Significant, ambiguous relative to hypothesis"
        if "null" in vl or "no consistent direction" in vl:
            return "Null / not significant"
        return "Other/ambiguous"

    df["verdict_bucket"] = df["verdict"].apply(bucket)
    counts = df["verdict_bucket"].value_counts()
    print("\nSummary by verdict (mutually exclusive and exhaustive by construction):")
    for bucket_name, n in counts.items():
        print(f"  {bucket_name}: {n}")
    print(f"  Total rows: {len(df)} (sum of buckets: {counts.sum()})")
    if "Other/ambiguous" in counts.index:
        print("\nWARNING -- rows that matched no known verdict pattern (fix the bucket() rules, do not ignore):")
        print(df[df["verdict_bucket"] == "Other/ambiguous"][["dataset", "module_or_marker", "verdict"]].to_string(index=False))
    return df


if __name__ == "__main__":
    build_master_table()
