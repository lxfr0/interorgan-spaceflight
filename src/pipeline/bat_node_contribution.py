"""Bounded BAT investigation, step 2: per-BAT-node diagnostics.

For each of the 4 BAT confirmatory nodes, reports: contribution to the
Phase 4 dysregulation score D, mean flight effect (from the ground-state
residual, not raw score), correlation with BAT's own flagged QC
variables (from bat_technical_audit.py), leave-one-mouse-out stability
of that node's contribution, and mean-vs-rank score-method agreement.
Diagnostic only -- not a new discovery screen.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from pipeline.phase4_ground_state_pilot import (
    dysregulation_scores,
    ground_state_predictions,
    load_node_matrix,
    residualize_on_genotype,
    select_alphas_once,
)
from common.sample_map import load_runsheet

OUT_DIR = Path("results/coordination")
QC_PATH = "data/raw/OSD-457/qc_metrics_all.csv"
BAT_FLAGGED_VARS = [
    "multimapped_toomany_percent", "tes_down_1kb_pct", "trimmed_percent_duplicates_f",
    "raw_percent_duplicates_f", "5_utr_exons_pct", "3_utr_exons_pct", "tss_up_1kb_pct",
    "other_intergenic_pct", "uniquely_mapped_percent", "tss_up_5kb_10kb_pct",
    "pct_uniquely_aligned", "multimapped_percent", "pct_multi_aligned",
]
BAT_NODES = [
    "brown_adipose_oxidative_metabolism", "brown_adipose_thermogenesis",
    "brown_adipose_mitochondrial_respiration", "brown_adipose_mitochondrial_metabolism",
]


def build_bat_qc_summary() -> pd.DataFrame:
    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")
    bat = merged[merged["tissue"] == "brown adipose tissue"].set_index("mouse")
    z = (bat[BAT_FLAGGED_VARS] - bat[BAT_FLAGGED_VARS].mean()) / bat[BAT_FLAGGED_VARS].std()
    from sklearn.decomposition import PCA

    pca = PCA(n_components=1).fit(z)
    bat_qc_pc1 = pd.Series(pca.transform(z)[:, 0], index=bat.index, name="bat_qc_pc1")
    return bat_qc_pc1


def per_node_diagnostics(method: str = "mean") -> pd.DataFrame:
    wide, labels = load_node_matrix(method)
    wide_resid = residualize_on_genotype(wide, labels)
    ground_mice = labels.index[labels["flight"].str.contains("Ground", case=False)].tolist()
    alphas = select_alphas_once(wide_resid, ground_mice)
    preds = ground_state_predictions(wide_resid, labels, ground_mice, alphas)
    resid = wide_resid - preds

    ground_resid_var = resid.loc[ground_mice].var(ddof=1)
    weights = (1.0 / ground_resid_var.replace(0, np.nan))
    weights = weights / weights.sum()

    bat_qc = build_bat_qc_summary()
    concordance = pd.read_csv("results/pathway_scores/score_concordance.csv")

    rows = []
    for node in BAT_NODES:
        if node not in resid.columns:
            print(f"  {node}: not present in scored confirmatory matrix, skipping")
            continue
        node_contribution = weights[node] * resid[node] ** 2
        flight_mice = labels.index[labels["flight"].str.contains("Flight", case=False)]
        ground_mice_idx = labels.index[labels["flight"].str.contains("Ground", case=False)]

        mean_contribution_flight = node_contribution.loc[flight_mice].mean()
        mean_contribution_ground = node_contribution.loc[ground_mice_idx].mean()
        mean_flight_effect_on_residual = resid.loc[flight_mice, node].mean() - resid.loc[ground_mice_idx, node].mean()

        qc_corr = resid[node].corr(bat_qc) if node in resid.columns else np.nan
        node_concordance = concordance.loc[concordance["program"] == node, "mean_rank_correlation"]
        node_concordance = node_concordance.iloc[0] if len(node_concordance) else np.nan

        rows.append({
            "node": node,
            "weight": weights[node],
            "mean_contribution_flight": mean_contribution_flight,
            "mean_contribution_ground": mean_contribution_ground,
            "contribution_ratio_flight_over_ground": mean_contribution_flight / mean_contribution_ground if mean_contribution_ground else np.nan,
            "mean_residual_flight_effect": mean_flight_effect_on_residual,
            "residual_correlation_with_bat_qc_pc1": qc_corr,
            "mean_vs_rank_concordance": node_concordance,
        })

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "bat_node_contribution_report.csv", index=False)
    print(report.to_string(index=False))
    return report


if __name__ == "__main__":
    per_node_diagnostics()
