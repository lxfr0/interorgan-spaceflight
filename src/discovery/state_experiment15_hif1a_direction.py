"""Discovery Project reframing -- HIF1A directionality: does spaceflight
raise or lower HIF1A-target activity itself (as opposed to just
correlating with Factor1)? Per tissue, per PROJECT_PROTOCOL.md's
within-genotype permutation scheme used everywhere else in this
project.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import numpy as np
import pandas as pd

from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet

OUT_DIR = Path("results/state_matrix")
N_PERMUTATIONS = 2000


def flight_ground_test(values: pd.Series, labels: pd.DataFrame, rng: np.random.Generator) -> tuple[float, float]:
    joined = values.rename("score").to_frame().join(labels)
    fl = joined.loc[joined["flight"].str.contains("Flight", case=False), "score"].mean()
    gc = joined.loc[joined["flight"].str.contains("Ground", case=False), "score"].mean()
    observed = fl - gc

    null = []
    for _ in range(N_PERMUTATIONS):
        perm = labels.copy()
        for genotype, idx in labels.groupby("genotype").groups.items():
            shuffled = labels.loc[idx, "flight"].sample(frac=1, random_state=rng.integers(1 << 31)).values
            perm.loc[idx, "flight"] = shuffled
        j = values.rename("score").to_frame().join(perm)
        f = j.loc[j["flight"].str.contains("Flight", case=False), "score"].mean()
        g = j.loc[j["flight"].str.contains("Ground", case=False), "score"].mean()
        null.append(f - g)
    # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
    b = int(np.sum(np.abs(null) >= abs(observed)))
    p = (b + 1) / (N_PERMUTATIONS + 1)
    return observed, p


def run_directionality_test(regulator: str = "HIF1A", seed: int = 0) -> pd.DataFrame:
    regulator_scores = pd.read_csv("results/state_matrix/experiment14_regulator_scores.csv")
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)
    labels = sample_map.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    rng = np.random.default_rng(seed)

    sub = regulator_scores[regulator_scores["regulator"] == regulator]
    rows = []
    for tissue, tissue_sub in sub.groupby("tissue"):
        values = tissue_sub.set_index("mouse")["score_z"]
        observed, p = flight_ground_test(values, labels.loc[values.index], rng)
        direction = "flight LOWER" if observed < 0 else "flight HIGHER"
        rows.append({"tissue": tissue, "flight_ground_diff": observed, "permutation_p": p, "direction": direction})
        print(f"  {tissue}: flight-ground diff={observed:.4f} ({direction}), p={p:.4f}")

    report = pd.DataFrame(rows).sort_values("permutation_p")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / f"experiment15_{regulator.lower()}_directionality.csv", index=False)
    print(f"\nWrote {OUT_DIR / f'experiment15_{regulator.lower()}_directionality.csv'}")
    return report


if __name__ == "__main__":
    run_directionality_test()
