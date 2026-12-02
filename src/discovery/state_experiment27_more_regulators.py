"""Discovery Project reframing -- Phase 2 (regulatory analysis)
completion: score the remaining prespecified Factor1/2
panel not already covered by the existing 13-regulator set (Experiment
16): LXR, IRF1, STAT2, IRF9, CEBPB.

TRRUST mouse targets available for IRF1 and CEBPB directly. LXR is
requested as a single entity but TRRUST only has NR1H3 (LXR-alpha)
mouse targets, not NR1H2 (LXR-beta) in either species -- scored as
NR1H3 alone, a declared limitation, not silently assumed complete. STAT2
and IRF9 have no mouse TRRUST entry; scored via their human target list
or dermatoched to mouse gene symbols by uppercasing, the same ortholog-
matching convention already used for HSF1 earlier in this project.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import pandas as pd

from discovery.state_experiment14_regulators import fetch_trrust_targets, score_regulators_per_tissue

OUT_DIR = Path("results/state_matrix")

NEW_REGULATOR_TF_GROUPS = {
    "LXR": ["NR1H3 mouse"],  # NR1H2 (LXR-beta) has no TRRUST entry in either species
    "IRF1": ["IRF1 mouse"],
    "STAT2": ["STAT2 human"],  # no mouse entry; ortholog-matched via uppercase, as for HSF1
    "IRF9": ["IRF9 human"],
    "CEBPB": ["CEBPB mouse"],
}


def build_new_regulator_gene_sets() -> dict[str, list[str]]:
    trrust = fetch_trrust_targets()
    regulator_sets = {}
    for regulator, tf_names in NEW_REGULATOR_TF_GROUPS.items():
        genes = set()
        for tf in tf_names:
            genes.update(g.upper() for g in trrust.get(tf, []))
        regulator_sets[regulator] = sorted(genes)
        print(f"{regulator}: {len(genes)} target genes (from {tf_names})")
    return regulator_sets


def run_new_regulator_scoring() -> pd.DataFrame:
    import discovery.state_experiment14_regulators as e14

    e14.REGULATOR_TF_GROUPS = NEW_REGULATOR_TF_GROUPS
    regulator_sets = build_new_regulator_gene_sets()
    scores = score_regulators_per_tissue(regulator_sets)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    scores.to_csv(OUT_DIR / "experiment27_new_regulator_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment27_new_regulator_scores.csv'}")
    return scores


if __name__ == "__main__":
    run_new_regulator_scoring()
