"""Phase 1: per-tissue QC audit and the frozen tissue-eligibility rule.
See PROJECT_PROTOCOL.md "Phase 1".

Fits QC ~ genotype * flight per tissue per QC variable. Available QC
variables in this OSD-457 deposit's qc_metrics_all.csv (verified
2026-07-19 -- RIN, overall alignment rate, and pct_assigned are present
as columns but 0/192 populated; no extraction-batch or sequencing-batch
column exists at all, so those two protocol-requested variables cannot
be audited here and are documented as unavailable, not silently skipped):
read_depth, rrna_contamination, gene_detected_gt10_pct,
raw_percent_duplicates_f, raw_percent_gc_f, uniquely_mapped_percent,
multimapped_percent.

Audits all 9 collected tissues (primary 6 + extended 2 + thymus) so
thymus's exclusion reason is documented against real data, not asserted.
Bone marrow isn't part of OSD-457 so it can't be audited here at all.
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

from common.sample_map import ALL_TISSUES, EXCLUDED_TISSUES, load_runsheet

QC_PATH = "data/raw/OSD-457/qc_metrics_all.csv"
QC_VARS = [
    "read_depth",
    "rrna_contamination",
    "gene_detected_gt10_pct",
    "raw_percent_duplicates_f",
    "raw_percent_gc_f",
    "uniquely_mapped_percent",
    "multimapped_percent",
]
UNAVAILABLE_VARS = ["rin", "extraction_batch", "sequencing_batch", "overall_alignment_rate", "pct_assigned"]
# "Flagged" uses BH-FDR q<0.05 across all 7 vars x 3 terms = 21 tests run
# within a tissue, not a raw p<0.01 threshold -- with only 12-24 mice per
# tissue, 21 uncorrected tests at p<0.01 would flag close to 1 term by
# chance alone even under a true null, which would wrongly disqualify
# most tissues including the ones PROJECT_PROTOCOL.md names as primary.
SEPARATION_Q_THRESHOLD = 0.05
AUDIT_TISSUES = ALL_TISSUES + EXCLUDED_TISSUES

# qc_metrics_all.csv's own "tissue" column uses "Mandible" for the tissue
# runsheet.csv (and this project's canonical naming) calls "Mandibular
# bone" -- verified 2026-07-19, a real naming mismatch between OSD-457's
# own metadata files, not a typo in this code.
QC_TISSUE_ALIAS = {"Mandibular bone": "Mandible"}


def load_qc_with_labels() -> pd.DataFrame:
    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])  # qc_metrics_all.csv's own tissue column is canonical here
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")
    return merged


def audit_tissue(df: pd.DataFrame, tissue: str) -> list[dict]:
    qc_tissue_name = QC_TISSUE_ALIAS.get(tissue, tissue)
    sub = df[df["tissue"] == qc_tissue_name].copy()
    sub["genotype"] = sub["genotype"].astype("category")
    sub["flight"] = sub["flight"].astype("category")

    rows = []
    for var in QC_VARS:
        model = smf.ols(f"{var} ~ C(genotype) * C(flight)", data=sub).fit()
        pvals = {k: v for k, v in model.pvalues.items() if k != "Intercept"}
        rows.append({"tissue": tissue, "qc_variable": var, "n": len(sub), **{f"p_{k}": v for k, v in pvals.items()}})
    return rows


def flag_with_fdr(qc_report: pd.DataFrame) -> pd.DataFrame:
    """BH-FDR correction within each tissue, across all its QC-variable x
    term p-values (7 vars x 3 terms = 21 tests) -- see SEPARATION_Q_THRESHOLD."""
    p_cols = [c for c in qc_report.columns if c.startswith("p_")]
    qc_report = qc_report.copy()
    qc_report["min_q"] = np.nan
    for tissue, idx in qc_report.groupby("tissue").groups.items():
        pvals = qc_report.loc[idx, p_cols].values.flatten()
        qvals = multipletests(pvals, method="fdr_bh")[1].reshape(len(idx), len(p_cols))
        qc_report.loc[idx, "min_q"] = qvals.min(axis=1)
    qc_report["flagged"] = qc_report["min_q"] < SEPARATION_Q_THRESHOLD
    return qc_report


def eligibility_rule(tissue_rows: list[dict], tissue: str, n_mice_available: int, n_full: int, consistent_prep: bool) -> dict:
    flags = [r for r in tissue_rows if r["tissue"] == tissue and r["flagged"]]
    return {
        "tissue": tissue,
        "consistent_assay_prep": consistent_prep,
        "n_qc_variables_flagged": len(flags),
        "flagged_variables": [r["qc_variable"] for r in flags],
        "animal_pairing_available": n_mice_available,
        "animal_pairing_full": n_mice_available == n_full,
        "eligible_primary": consistent_prep and len(flags) == 0 and n_mice_available == n_full,
        "eligible_extended": consistent_prep and len(flags) == 0 and n_mice_available >= n_full // 2,
    }


def run_phase1_qc_audit() -> tuple[pd.DataFrame, pd.DataFrame]:
    df = load_qc_with_labels()
    n_full = df["mouse"].nunique()

    all_rows = []
    for tissue in AUDIT_TISSUES:
        all_rows.extend(audit_tissue(df, tissue))
    qc_report = flag_with_fdr(pd.DataFrame(all_rows))
    flagged_rows = qc_report.to_dict("records")

    eligibility_rows = []
    for tissue in AUDIT_TISSUES:
        qc_tissue_name = QC_TISSUE_ALIAS.get(tissue, tissue)
        n_mice = df.loc[df["tissue"] == qc_tissue_name, "mouse"].nunique()
        consistent_prep = tissue not in EXCLUDED_TISSUES  # thymus differs in library selection, verified in PROJECT_PROTOCOL.md
        eligibility_rows.append(eligibility_rule(flagged_rows, tissue, n_mice, n_full, consistent_prep))
    eligibility = pd.DataFrame(eligibility_rows)

    Path("results/qc").mkdir(parents=True, exist_ok=True)
    Path("data_manifest").mkdir(parents=True, exist_ok=True)
    qc_report.to_csv("results/qc/phase1_qc_report.csv", index=False)
    eligibility.to_csv("data_manifest/tissue_eligibility.csv", index=False)

    print(f"QC variables unavailable in this deposit (documented, not audited): {UNAVAILABLE_VARS}")
    print(qc_report[qc_report["flagged"]][["tissue", "qc_variable", "min_q"]] if qc_report["flagged"].any() else "No QC variable flagged at BH-FDR q<0.05 in any tissue.")
    print("\nEligibility table:")
    print(eligibility[["tissue", "consistent_assay_prep", "n_qc_variables_flagged", "eligible_primary", "eligible_extended"]])
    return qc_report, eligibility


if __name__ == "__main__":
    run_phase1_qc_audit()
