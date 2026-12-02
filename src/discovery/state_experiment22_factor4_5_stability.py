"""Discovery Project reframing -- Factor4/5 stability: bootstrap and
score-level leave-one-mouse-out, testing the GENOTYPE effect (not
flight, since that's what these two factors actually carry -- see
Experiment 18).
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


def genotype_diff(values: pd.Series, labels: pd.DataFrame) -> float:
    joined = values.rename("v").to_frame().join(labels)
    return joined.loc[joined["genotype"] == "Wild Type", "v"].mean() - joined.loc[joined["genotype"] == "Nrf2KO", "v"].mean()


def run_factor4_5_stability(seed: int = 0) -> dict:
    scores = pd.read_csv("results/state_matrix/experiment8_mofa_factor_scores.csv", index_col=0)
    labels = scores[["genotype", "flight"]]
    rng = np.random.default_rng(seed)

    results = {}
    for factor in ["Factor4", "Factor5"]:
        values = scores[factor]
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
            boot_diffs.append(genotype_diff(v, l))
        boot_stability = stability_fraction(boot_diffs)

        loo_diffs = []
        for held_out in values.index:
            kept = [m for m in values.index if m != held_out]
            loo_diffs.append(genotype_diff(values.loc[kept], labels.loc[kept]))
        loo_stability = stability_fraction(loo_diffs)

        print(f"{factor}: bootstrap stability={boot_stability:.3f}, LOMO (score-level) stability={loo_stability:.3f}")
        results[factor] = {"bootstrap_stability": boot_stability, "loo_stability": loo_stability}

    pd.DataFrame(results).T.to_csv(OUT_DIR / "experiment22_factor4_5_stability.csv")
    print(f"\nWrote {OUT_DIR / 'experiment22_factor4_5_stability.csv'}")
    return results


if __name__ == "__main__":
    run_factor4_5_stability()
