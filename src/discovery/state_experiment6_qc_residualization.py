"""Discovery Project reframing -- Phase 2 of the tissue-robustness
follow-up plan: a QC-aware organismal state model.

Rather than fully excluding BAT and Liver (Experiment 4/5's approach,
which showed the state survives without them but found no clean
driver), this recovers whatever QC-independent signal those two tissues
carry: for each of the 6 primary tissues, build a per-sample QC-PC1 from
the 7 core QC variables (same ones from phase1_qc_audit.py), then
regress each of the 34 secondary-atlas program scores on that tissue's
own QC-PC1 (OLS, intercept kept so the mean level isn't zeroed out, only
the QC-explained component removed) and keep the residual + intercept as
the QC-corrected score.

This is a per-tissue, per-program simple regression residualization --
not ComBat/RUV/SVA (those assume either a discrete batch label, which
doesn't exist here, or extract surrogate variables from the expression
data itself, which risks removing real flight-correlated biology along
with technical noise; a single QC-PC1 built purely from independent
technical metrics is more conservative and interpretable for a first
pass). Method choice logged, not silently assumed.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from pipeline.phase1_qc_audit import QC_TISSUE_ALIAS, QC_VARS
from common.sample_map import PRIMARY_TISSUES, load_runsheet
from discovery.state_experiment1_matrix import SECONDARY_PATH

OUT_DIR = Path("results/state_matrix")
QC_PATH = "data/raw/OSD-457/qc_metrics_all.csv"


def build_all_tissue_qc_pc1() -> pd.DataFrame:
    """One row per (mouse, tissue): that tissue's own QC-PC1 for that mouse."""
    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")

    rows = []
    for tissue in PRIMARY_TISSUES:
        qc_tissue_name = QC_TISSUE_ALIAS.get(tissue, tissue)
        sub = merged[merged["tissue"] == qc_tissue_name].set_index("mouse")
        usable_vars = [v for v in QC_VARS if sub[v].std(ddof=1) > 0]  # e.g. raw_percent_gc_f is constant in Liver/WAT
        z = (sub[usable_vars] - sub[usable_vars].mean()) / sub[usable_vars].std(ddof=1)
        pc1 = PCA(n_components=1).fit_transform(z)[:, 0]
        for mouse, val in zip(sub.index, pc1):
            rows.append({"mouse": mouse, "tissue": tissue, "qc_pc1": val})
    return pd.DataFrame(rows)


def residualize_on_qc(method: str = "mean") -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(SECONDARY_PATH)
    df = df[(df["method"] == method) & (df["tissue"].isin(PRIMARY_TISSUES))].copy()
    qc_pc1 = build_all_tissue_qc_pc1()
    df = df.merge(qc_pc1, on=["mouse", "tissue"], how="left")

    corrected_rows = []
    for (tissue, program), sub in df.groupby(["tissue", "program"]):
        sub = sub.copy()
        x = sub["qc_pc1"].values
        y = sub["score"].values
        slope, intercept = np.polyfit(x, y, 1)
        sub["score_qc_corrected"] = y - slope * x  # keep intercept: mean level preserved, only QC slope removed
        corrected_rows.append(sub)

    corrected = pd.concat(corrected_rows, ignore_index=True)
    corrected["column"] = corrected["tissue"].str.replace(" ", "_") + "::" + corrected["program"]
    wide = corrected.pivot(index="mouse", columns="column", values="score_qc_corrected")
    labels = corrected.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    wide = wide.loc[labels.index]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    wide.join(labels).to_csv(OUT_DIR / "organismal_state_matrix_qc_corrected.csv")
    print(f"QC-corrected state matrix: {wide.shape[0]} mice x {wide.shape[1]} features")
    print(f"Wrote {OUT_DIR / 'organismal_state_matrix_qc_corrected.csv'}")
    return wide, labels


if __name__ == "__main__":
    residualize_on_qc()
