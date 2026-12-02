"""Discovery Project reframing -- Experiment 3: which organ best predicts
the rest-of-body state?

Design note (avoiding circularity): for each candidate driver tissue T,
the "whole-organism state" it's asked to predict is PC1 computed from
the OTHER 5 primary tissues only (never including T's own data) --
otherwise a tissue would be partly predicting a target built from
itself, inflating its apparent importance. This is a real methodological
choice this analysis makes that the original plan didn't specify.

Per the answered clarifying question: brown adipose tissue (BAT) stays
in as a candidate driver (its QC issue -- see PROJECT_PROTOCOL.md's
bounded BAT investigation -- is about whether ITS OWN dysregulation
score reflects biology or degradation, not about whether other tissues'
data is trustworthy), but its result is reported with that caveat
attached, and the ranking is also shown with BAT excluded so a reader
can't miss a BAT-driven ranking the way this project almost did before.

Model: ElasticNetCV (34 features, ~19-20 training mice per fold --
already at the edge of what regularized linear regression can do; a
random forest or PLS alternative is not added given the same
overparameterization concern this project has raised about flexible
methods at this sample size). Honest R^2 via leave-one-mouse-out outer
loop, alpha/l1_ratio selected by RidgeCV-style inner CV only on the
training fold each time.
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

from discovery.state_experiment1_matrix import build_state_matrix
from discovery.state_experiment2_discovery import PRIMARY_TISSUE_PREFIXES

OUT_DIR = Path("results/state_matrix")
BAT_PREFIX = "brown_adipose_tissue"


def tissue_columns(wide: pd.DataFrame, tissue_prefix: str) -> list[str]:
    return [c for c in wide.columns if c.startswith(tissue_prefix + "::")]


def leave_tissue_out_pc1(wide: pd.DataFrame, exclude_prefix: str) -> pd.Series:
    other_prefixes = [p for p in PRIMARY_TISSUE_PREFIXES if p != exclude_prefix]
    cols = [c for c in wide.columns if any(c.startswith(p + "::") for p in other_prefixes)]
    z = (wide[cols] - wide[cols].mean()) / wide[cols].std(ddof=1)
    pc1 = PCA(n_components=1).fit_transform(z)[:, 0]
    return pd.Series(pc1, index=wide.index)


def lomo_r2(x: pd.DataFrame, y: pd.Series) -> float:
    preds = pd.Series(index=x.index, dtype=float)
    for held_out in x.index:
        train_idx = [m for m in x.index if m != held_out]
        model = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9, 1.0], cv=5, max_iter=5000)
        model.fit(x.loc[train_idx], y.loc[train_idx])
        preds[held_out] = model.predict(x.loc[[held_out]])[0]
    ss_res = ((y - preds) ** 2).sum()
    ss_tot = ((y - y.mean()) ** 2).sum()
    return 1 - ss_res / ss_tot


def run_experiment3() -> pd.DataFrame:
    wide, labels = build_state_matrix()
    rows = []
    for tissue_prefix in PRIMARY_TISSUE_PREFIXES:
        target = leave_tissue_out_pc1(wide, tissue_prefix)
        x = wide[tissue_columns(wide, tissue_prefix)]
        z = (x - x.mean()) / x.std(ddof=1)
        r2 = lomo_r2(z, target)
        rows.append({"tissue": tissue_prefix, "n_features": z.shape[1], "lomo_r2_predicting_rest_of_body_pc1": r2,
                      "note": "QC issue -- see bounded BAT investigation, interpret cautiously" if tissue_prefix == BAT_PREFIX else ""})
        print(f"  {tissue_prefix}: LOMO R^2 = {r2:.4f}" + (" [BAT: QC-caveated, see note]" if tissue_prefix == BAT_PREFIX else ""))

    report = pd.DataFrame(rows).sort_values("lomo_r2_predicting_rest_of_body_pc1", ascending=False)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment3_organ_driver_ranking.csv", index=False)

    print("\nFull ranking (including BAT, flagged):")
    print(report[["tissue", "lomo_r2_predicting_rest_of_body_pc1"]].to_string(index=False))

    without_bat = report[report["tissue"] != BAT_PREFIX]
    print("\nRanking with BAT excluded as a candidate driver (per the QC caveat):")
    print(without_bat[["tissue", "lomo_r2_predicting_rest_of_body_pc1"]].to_string(index=False))

    return report


if __name__ == "__main__":
    run_experiment3()
