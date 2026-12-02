"""Bounded BAT investigation, step 1: comprehensive technical QC sweep.

Following the prespecified Path A decision after the Gate 4B mixed result:
determine whether BAT's flight-associated QC shift is explained by any
recoverable technical variable. OSD-457 has no run/lane/flowcell/
library-prep-date/extraction-batch field anywhere (confirmed against the
ISA assay file and GEO/SRA per-sample records already) -- those cannot
be audited. What CAN be audited: every other numeric QC variable
GeneLab's pipeline actually reports (gene-body coverage, sense/
antisense ratio, exonic/intronic/intergenic read distribution, GC
percentile AUCs, TSS/TES read distribution, duplication, mapping/
multimapping breakdown) -- 63 usable columns for BAT, far more than the
7 used in the original Phase 1 screen.

Runs QC ~ genotype*flight per variable for BAT, BH-FDR corrected, and
for comparison runs the same sweep on Spleen (a clean, non-flagged
tissue) so a variable that flags in BOTH is more likely a study-wide
pattern than something BAT-specific.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

from common.sample_map import load_runsheet

QC_PATH = "data/raw/OSD-457/qc_metrics_all.csv"
OUT_DIR = Path("results/qc")

EXCLUDE_COLS = {
    "organism_part", "cell_line", "cell_type", "secondary_organism", "seed_source", "mix",
    "rin", "overall_alignment_rate", "pct_assigned", "peak_inner_dist", "peak_inner_dist_pct_reads",
    "total_reads", "aligned_none", "aligned_one", "aligned_multi", "total_count", "num_assigned",
    "num_unassigned_nofeatures", "num_unassigned_ambiguity", "pct_unassigned_nofeatures", "pct_unassigned_ambiguity",
}


def usable_numeric_columns(qc: pd.DataFrame, tissue: str) -> list[str]:
    sub = qc[qc["tissue"] == tissue]
    numeric = sub.select_dtypes(include="number").columns
    return [c for c in numeric if c not in EXCLUDE_COLS and sub[c].notna().all() and sub[c].std() > 0]


def audit_tissue_comprehensive(qc_with_labels: pd.DataFrame, tissue: str) -> pd.DataFrame:
    sub = qc_with_labels[qc_with_labels["tissue"] == tissue].copy()
    sub["genotype"] = sub["genotype"].astype("category")
    sub["flight"] = sub["flight"].astype("category")
    cols = usable_numeric_columns(qc_with_labels, tissue)

    rows = []
    for var in cols:
        model = smf.ols(f"Q('{var}') ~ C(genotype) * C(flight)", data=sub).fit()
        pvals = {k: v for k, v in model.pvalues.items() if k != "Intercept"}
        rows.append({"tissue": tissue, "qc_variable": var, **{f"p_{k}": v for k, v in pvals.items()}})

    df = pd.DataFrame(rows)
    p_cols = [c for c in df.columns if c.startswith("p_")]
    df["min_q"] = multipletests(df[p_cols].values.flatten(), method="fdr_bh")[1].reshape(len(df), len(p_cols)).min(axis=1)
    df["flagged"] = df["min_q"] < 0.05
    return df.sort_values("min_q")


def run_bat_technical_audit() -> pd.DataFrame:
    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")
    merged.loc[merged["tissue"] == "Mandible", "tissue"] = "Mandibular bone"

    bat_report = audit_tissue_comprehensive(merged, "brown adipose tissue")
    spleen_report = audit_tissue_comprehensive(merged, "Spleen")  # clean-tissue comparison

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    bat_report.to_csv(OUT_DIR / "bat_technical_audit_full.csv", index=False)
    spleen_report.to_csv(OUT_DIR / "spleen_technical_audit_full_comparison.csv", index=False)

    print(f"BAT: {len(bat_report)} QC variables tested, {bat_report['flagged'].sum()} flagged at BH-FDR q<0.05:")
    print(bat_report[bat_report["flagged"]][["qc_variable", "min_q"]].to_string(index=False))
    print(f"\nSpleen (clean-tissue comparison): {len(spleen_report)} tested, {spleen_report['flagged'].sum()} flagged:")
    print(spleen_report[spleen_report["flagged"]][["qc_variable", "min_q"]].to_string(index=False))

    bat_flagged = set(bat_report.loc[bat_report["flagged"], "qc_variable"])
    spleen_flagged = set(spleen_report.loc[spleen_report["flagged"], "qc_variable"])
    shared = bat_flagged & spleen_flagged
    print(f"\nVariables flagged in BOTH BAT and Spleen (study-wide pattern, not BAT-specific): {shared or 'none'}")
    print(f"Variables flagged ONLY in BAT: {bat_flagged - spleen_flagged or 'none'}")
    return bat_report


if __name__ == "__main__":
    run_bat_technical_audit()
