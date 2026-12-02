"""Discovery Project reframing -- given Experiment 4 showed the
organismal-state signal survives removing BAT and Liver entirely, this
asks: among the 4 QC-clean tissues (Spleen, Cerebrum, Temporal Bone,
White adipose), which one drives the *rest* of that clean state?

Same non-circular design as state_experiment3_organ_drivers.py, but the
target and candidate pool are both restricted to the 4 clean tissues --
BAT and Liver play no role anywhere in this analysis, not as predictors
and not as part of the target.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import pandas as pd

from discovery.state_experiment1_matrix import build_state_matrix
from discovery.state_experiment3_organ_drivers import lomo_r2, tissue_columns
from sklearn.decomposition import PCA

OUT_DIR = Path("results/state_matrix")
CLEAN_TISSUES = ["Spleen", "Cerebrum", "Temporal_Bone", "white_adipose_tissue"]


def leave_tissue_out_pc1_clean(wide: pd.DataFrame, exclude_prefix: str) -> pd.Series:
    other = [p for p in CLEAN_TISSUES if p != exclude_prefix]
    cols = [c for c in wide.columns if any(c.startswith(p + "::") for p in other)]
    z = (wide[cols] - wide[cols].mean()) / wide[cols].std(ddof=1)
    pc1 = PCA(n_components=1).fit_transform(z)[:, 0]
    return pd.Series(pc1, index=wide.index)


def run_clean_driver_ranking() -> pd.DataFrame:
    wide, labels = build_state_matrix()
    rows = []
    for tissue_prefix in CLEAN_TISSUES:
        target = leave_tissue_out_pc1_clean(wide, tissue_prefix)
        x = wide[tissue_columns(wide, tissue_prefix)]
        z = (x - x.mean()) / x.std(ddof=1)
        r2 = lomo_r2(z, target)
        rows.append({"tissue": tissue_prefix, "n_features": z.shape[1], "lomo_r2_predicting_rest_of_clean_body_pc1": r2})
        print(f"  {tissue_prefix}: LOMO R^2 = {r2:.4f}")

    report = pd.DataFrame(rows).sort_values("lomo_r2_predicting_rest_of_clean_body_pc1", ascending=False)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment5_clean_driver_ranking.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'experiment5_clean_driver_ranking.csv'}")
    print(report.to_string(index=False))
    return report


if __name__ == "__main__":
    run_clean_driver_ranking()
