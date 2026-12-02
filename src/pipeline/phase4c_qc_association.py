"""Phase 4 Gate 4B, part 2: does the dysregulation score D track QC rather
than (or in addition to) flight? See PROJECT_PROTOCOL.md's dated
addendum. Builds a per-mouse, cross-tissue QC summary from
qc_metrics_all.csv, correlates it with D and with each node's own
residual, and fits D ~ flight + genotype + QC.

Per PROJECT_PROTOCOL.md's own caution (added after external review): do
not treat "D collapses after adding QC" as automatic proof of a technical
artifact, and do not treat "D survives" as automatic proof of biology --
if flight and QC are highly collinear (expected, since QC values differ
by flight status in some tissues), the adjusted model is partly
extrapolating. Report the raw correlation, the coefficient attenuation,
and the flight/QC overlap explicitly so this isn't oversold either way.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from pipeline.phase4_ground_state_pilot import (
    dysregulation_scores,
    ground_state_predictions,
    load_node_matrix,
    residualize_on_genotype,
    select_alphas_once,
)
from common.sample_map import PRIMARY_TISSUES

QC_PATH = "data/raw/OSD-457/qc_metrics_all.csv"
QC_VARS = [
    "read_depth", "rrna_contamination", "gene_detected_gt10_pct",
    "raw_percent_duplicates_f", "raw_percent_gc_f", "uniquely_mapped_percent", "multimapped_percent",
]
QC_TISSUE_ALIAS = {"Mandibular bone": "Mandible"}
OUT_DIR = Path("results/coordination")


def build_mouse_qc_summary() -> pd.DataFrame:
    """One row per mouse: each QC var standardized within tissue (so a
    tissue with naturally higher read depth doesn't just relabel that
    mouse as "better QC"), then averaged across the 6 primary tissues."""
    from common.sample_map import load_runsheet

    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")
    merged = merged[merged["tissue"].isin(PRIMARY_TISSUES)]

    z = merged.copy()
    for var in QC_VARS:
        z[var] = merged.groupby("tissue")[var].transform(lambda s: (s - s.mean()) / s.std(ddof=1))

    per_mouse = z.groupby("mouse")[QC_VARS].mean()
    qc_pc1 = per_mouse.sub(per_mouse.mean()).div(per_mouse.std())
    from sklearn.decomposition import PCA

    pca = PCA(n_components=1).fit(qc_pc1.fillna(0))
    per_mouse["qc_pc1"] = pca.transform(qc_pc1.fillna(0))[:, 0]
    return per_mouse


def run_qc_association(method: str = "mean") -> dict:
    wide, labels = load_node_matrix(method)
    wide_resid = residualize_on_genotype(wide, labels)
    ground_mice = labels.index[labels["flight"].str.contains("Ground", case=False)].tolist()
    alphas = select_alphas_once(wide_resid, ground_mice)
    preds = ground_state_predictions(wide_resid, labels, ground_mice, alphas)
    d_scores = dysregulation_scores(wide_resid, preds, ground_mice)

    qc_summary = build_mouse_qc_summary()
    data = labels.join(d_scores.rename("D")).join(qc_summary[["qc_pc1"]])

    raw_corr = data["D"].corr(data["qc_pc1"])
    flight_qc_corr = data["flight"].str.contains("Flight", case=False).astype(int).corr(data["qc_pc1"])

    m1 = smf.ols("D ~ C(genotype) + C(flight)", data=data).fit()
    m2 = smf.ols("D ~ C(genotype) + C(flight) + qc_pc1", data=data).fit()
    flight_coef_1 = m1.params.get("C(flight)[T.Space Flight]", np.nan)
    flight_coef_2 = m2.params.get("C(flight)[T.Space Flight]", np.nan)
    flight_p_1 = m1.pvalues.get("C(flight)[T.Space Flight]", np.nan)
    flight_p_2 = m2.pvalues.get("C(flight)[T.Space Flight]", np.nan)

    result = {
        "raw_D_qc_pc1_correlation": raw_corr,
        "flight_qc_pc1_correlation": flight_qc_corr,
        "flight_coef_without_qc": flight_coef_1,
        "flight_coef_with_qc": flight_coef_2,
        "flight_coef_attenuation_pct": 100 * (1 - flight_coef_2 / flight_coef_1) if flight_coef_1 else np.nan,
        "flight_p_without_qc": flight_p_1,
        "flight_p_with_qc": flight_p_2,
        "qc_pc1_coef": m2.params.get("qc_pc1", np.nan),
        "qc_pc1_p": m2.pvalues.get("qc_pc1", np.nan),
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pd.Series(result).to_csv(OUT_DIR / "phase4c_qc_association.csv")
    data.to_csv(OUT_DIR / "phase4c_mouse_d_and_qc.csv")

    print(f"D vs QC-PC1 raw correlation: {raw_corr:.3f}")
    print(f"Flight vs QC-PC1 correlation (collinearity check): {flight_qc_corr:.3f}")
    print(f"Flight coefficient on D: {flight_coef_1:.4f} (p={flight_p_1:.4f}) without QC -> "
          f"{flight_coef_2:.4f} (p={flight_p_2:.4f}) with QC-PC1 "
          f"({result['flight_coef_attenuation_pct']:.1f}% attenuation)")
    print(f"QC-PC1's own coefficient on D: {result['qc_pc1_coef']:.4f} (p={result['qc_pc1_p']:.4f})")
    return result


if __name__ == "__main__":
    run_qc_association()
