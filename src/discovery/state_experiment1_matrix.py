"""Discovery Project (2026-07-19 reframing): "Spaceflight-Induced
Organismal State Transition" -- Experiment 1: the Organismal State
Matrix.

Reuses this repo's existing Phase 2 secondary-atlas scores
(results/pathway_scores/secondary_matrix.csv: 36 programs x 8 tissues,
"mean" ssGSEA method as primary) rather than re-deriving anything --
same OSD-457 data, same QC audit, same pathway scoring already verified
against real data earlier this session. The secondary atlas's 16
families (mitochondrial respiration, glycolysis, fatty-acid oxidation,
lipid synthesis, insulin response, inflammatory signaling, interferon
response, antioxidant stress, ECM, tissue repair, vascular/coagulation,
circadian, apoptosis, DNA-damage, bone/mineral, neuroinflammatory/
synaptic-stress) map directly onto the new plan's metabolic/immune/
stress/remodeling categories, so no new pathway freeze was needed.

Output: one row per mouse, one column per (tissue, program) pair --
"Mouse | BAT_mitochondrial_respiration | Liver_lipid_... | ..." -- plus
genotype/flight labels. This is the matrix every later experiment in
this reframing builds from.

Known caveat carried forward, not re-litigated here: brown adipose
tissue (BAT) has a QC profile consistent with RNA degradation (see
PROJECT_PROTOCOL.md's bounded BAT investigation addendum) that is not
resolved. It stays IN this matrix -- exclusion/inclusion is handled
per-analysis in Experiment 3, not by removing it from the base matrix.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import pandas as pd

SECONDARY_PATH = Path("results/pathway_scores/secondary_matrix.csv")
OUT_DIR = Path("results/state_matrix")


def build_state_matrix(method: str = "mean") -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(SECONDARY_PATH)
    df = df[df["method"] == method].copy()
    df["column"] = df["tissue"].str.replace(" ", "_") + "::" + df["program"]

    wide = df.pivot(index="mouse", columns="column", values="score")
    labels = df.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    wide = wide.loc[labels.index]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    wide.join(labels).to_csv(OUT_DIR / "organismal_state_matrix.csv")

    print(f"Organismal State Matrix: {wide.shape[0]} mice x {wide.shape[1]} (tissue, program) features")
    print(f"Tissues: {sorted(df['tissue'].unique())}")
    print(f"Programs per tissue: {df.groupby('tissue')['program'].nunique().to_dict()}")
    print(f"Wrote {OUT_DIR / 'organismal_state_matrix.csv'}")
    return wide, labels


if __name__ == "__main__":
    build_state_matrix()
