"""Discovery Project reframing -- Factor2 stability: bootstrap (mouse-
level resampling of already-fit scores) and a lighter leave-one-mouse-
out check (drop-and-recompute on already-fit scores, not a full MOFA
refit the way the primary Adaptation State Score got in Experiment 13 --
declared as a lighter check appropriate for a secondary factor, not the
headline).
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from common.validation import bootstrap_mice, stability_fraction

OUT_DIR = Path("results/state_matrix")
N_BOOTSTRAPS = 1000


def flight_diff(values: pd.Series, labels: pd.DataFrame) -> float:
    joined = values.rename("v").to_frame().join(labels)
    return (
        joined.loc[joined["flight"].str.contains("Flight", case=False), "v"].mean()
        - joined.loc[joined["flight"].str.contains("Ground", case=False), "v"].mean()
    )


def run_factor2_stability(seed: int = 0) -> dict:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    values = scores["Factor2"]
    labels = scores[["genotype", "flight"]]
    rng = np.random.default_rng(seed)

    cells = labels.groupby(["genotype", "flight"]).groups
    boot_diffs = []
    for _ in range(N_BOOTSTRAPS):
        sample = []
        for _, idx in cells.items():
            sample.extend(bootstrap_mice(list(idx), rng))
        dedup = [f"{m}__{i}" for i, m in enumerate(sample)]
        v = pd.Series(values.loc[sample].values, index=dedup)
        l = labels.loc[sample].copy()
        l.index = dedup
        boot_diffs.append(flight_diff(v, l))
    boot_stability = stability_fraction(boot_diffs)

    loo_diffs = []
    for held_out in values.index:
        kept = [m for m in values.index if m != held_out]
        loo_diffs.append(flight_diff(values.loc[kept], labels.loc[kept]))
    loo_stability = stability_fraction(loo_diffs)

    print(f"Factor2 bootstrap direction-stability: {boot_stability:.3f}")
    print(f"Factor2 leave-one-mouse-out (score-level) direction-stability: {loo_stability:.3f}")

    result = {"bootstrap_stability": boot_stability, "loo_stability": loo_stability}
    pd.Series(result).to_csv(OUT_DIR / "experiment19_factor2_stability.csv")
    return result


if __name__ == "__main__":
    run_factor2_stability()
