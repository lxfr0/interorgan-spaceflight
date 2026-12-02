"""Discovery Project reframing -- rerun the PCA state-discovery test and
the organ-driver ranking on the QC-corrected 6-tissue matrix (Experiment
6), rather than the raw one (Experiment 2/3) or the BAT/Liver-excluded
one (Experiment 4/5). This is the direct test of whether BAT and Liver's
apparent importance was *entirely* QC-driven (should shrink toward the
clean-tissue-only picture once corrected), *partially* QC-driven (some
signal remains but attenuated), or *unaffected* (a per-tissue QC-PC1
regression doesn't touch it, meaning the earlier concern doesn't apply
this way either).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import ElasticNetCV

from discovery.state_experiment2_discovery import N_PCS_FOR_TEST, PRIMARY_TISSUE_PREFIXES, permutation_test
from discovery.state_experiment3_organ_drivers import lomo_r2, tissue_columns
from discovery.state_experiment6_qc_residualization import residualize_on_qc

OUT_DIR = Path("results/state_matrix")


def run_pca_corrected(wide: pd.DataFrame, n_components: int = 5):
    z = (wide - wide.mean()) / wide.std(ddof=1)
    pca = PCA(n_components=n_components).fit(z)
    scores = pd.DataFrame(pca.transform(z), index=wide.index, columns=[f"PC{i+1}" for i in range(n_components)])
    loadings = pd.DataFrame(pca.components_.T, index=wide.columns, columns=scores.columns)
    return scores, loadings, pca


def leave_tissue_out_pc1_corrected(wide: pd.DataFrame, exclude_prefix: str) -> pd.Series:
    other = [p for p in PRIMARY_TISSUE_PREFIXES if p != exclude_prefix]
    cols = [c for c in wide.columns if any(c.startswith(p + "::") for p in other)]
    z = (wide[cols] - wide[cols].mean()) / wide[cols].std(ddof=1)
    pc1 = PCA(n_components=1).fit_transform(z)[:, 0]
    return pd.Series(pc1, index=wide.index)


def run_state_discovery_corrected(seed: int = 0) -> dict:
    wide, labels = residualize_on_qc()

    print("Re-running PCA state discovery on QC-corrected data...")
    scores, loadings, pca = run_pca_corrected(wide)
    print(f"Variance explained PC1-5: {np.round(pca.explained_variance_ratio_, 3).tolist()}")
    rng = np.random.default_rng(seed)
    observed, p = permutation_test(scores, labels, N_PCS_FOR_TEST, rng)
    print(f"Flight-vs-ground centroid distance (QC-corrected): {observed:.4f}, permutation p={p:.4f}")

    tissue_share = {}
    for pc in ["PC1", "PC2"]:
        tissue = pd.Series(loadings.index).str.split("::").str[0]
        share = (loadings[pc] ** 2).groupby(tissue.values).sum()
        share = (share / share.sum()).sort_values(ascending=False)
        tissue_share[pc] = share.to_dict()
        print(f"{pc} tissue variance share (QC-corrected): {share.round(3).to_dict()}")

    scores.join(labels).to_csv(OUT_DIR / "experiment7_pca_scores_qc_corrected.csv")
    loadings.to_csv(OUT_DIR / "experiment7_pca_loadings_qc_corrected.csv")

    print("\nRe-running organ-driver ranking on QC-corrected data (all 6 tissues)...")
    rows = []
    for tissue_prefix in PRIMARY_TISSUE_PREFIXES:
        target = leave_tissue_out_pc1_corrected(wide, tissue_prefix)
        x = wide[tissue_columns(wide, tissue_prefix)]
        z = (x - x.mean()) / x.std(ddof=1)
        r2 = lomo_r2(z, target)
        rows.append({"tissue": tissue_prefix, "lomo_r2_qc_corrected": r2})
        print(f"  {tissue_prefix}: LOMO R^2 (QC-corrected) = {r2:.4f}")

    driver_report = pd.DataFrame(rows).sort_values("lomo_r2_qc_corrected", ascending=False)
    driver_report.to_csv(OUT_DIR / "experiment7_organ_driver_ranking_qc_corrected.csv", index=False)
    print("\nQC-corrected organ-driver ranking:")
    print(driver_report.to_string(index=False))

    return {"centroid_distance": observed, "permutation_p": p, "pc1_2_tissue_share": tissue_share, "driver_ranking": driver_report}


if __name__ == "__main__":
    run_state_discovery_corrected()
