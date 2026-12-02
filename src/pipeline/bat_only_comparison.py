"""Bounded BAT investigation, step 3: does BAT alone reproduce the full
result? Reuses phase4b_sensitivity.run_variant on: BAT-only (4 nodes,
including the accidental duplicate noted below), non-BAT (already
computed as "exclude_BAT" in phase4b_sensitivity_report.csv, p=0.144),
the full 22-node system, and BAT plus one other tissue's nodes at a
time.

Design note found during bat_node_contribution.py: brown_adipose_
oxidative_metabolism (axis 1) and brown_adipose_mitochondrial_metabolism
(axis 3) were both assigned HALLMARK::Oxidative Phosphorylation in
config/confirmatory_nodes.json -- they are the identical measurement
under two node names, not an independent replication. This inflates
BAT's node count (4 nominal, 3 distinct) and double-weights that one
signal in any BAT-inclusive D score. Flagged here, not silently
corrected -- correcting it would change Phase 4/Gate 4B's already-
reported numbers, which stand as originally computed; a fixed version
belongs in a dated follow-up, not a retroactive edit.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import pandas as pd

from pipeline.phase4_ground_state_pilot import residualize_on_genotype
from pipeline.phase4b_sensitivity import run_variant
from pipeline.phase4_ground_state_pilot import load_node_matrix

CONFIRMATORY_CONFIG = Path("config/confirmatory_nodes.json")
OUT_DIR = Path("results/coordination")

BAT_NODES = [
    "brown_adipose_oxidative_metabolism", "brown_adipose_thermogenesis",
    "brown_adipose_mitochondrial_respiration", "brown_adipose_mitochondrial_metabolism",
]


def nodes_for_tissue(tissue: str, confirmatory: dict, available: list[str]) -> list[str]:
    return [n for n in available if confirmatory[n]["tissue"] == tissue]


def run_bat_comparisons(method: str = "mean", seed: int = 0) -> pd.DataFrame:
    wide, labels = load_node_matrix(method)
    wide_resid = residualize_on_genotype(wide, labels)
    confirmatory = json.loads(CONFIRMATORY_CONFIG.read_text())
    confirmatory = {k: v for k, v in confirmatory.items() if k in wide.columns}

    pooled_nodes = [n for n, info in confirmatory.items() if info["tissue"] is None]
    bat_available = [n for n in BAT_NODES if n in wide.columns]

    results = []
    print("BAT-only (4 nodes, no pooled axis-4)...")
    results.append(run_variant(wide_resid[bat_available], labels, "BAT_only", seed))

    for tissue in ["Spleen", "Cerebrum", "Liver", "white adipose tissue"]:
        combo_nodes = bat_available + nodes_for_tissue(tissue, confirmatory, list(wide.columns))
        print(f"BAT + {tissue} ({len(combo_nodes)} nodes)...")
        results.append(run_variant(wide_resid[combo_nodes], labels, f"BAT_plus_{tissue.replace(' ', '_')}", seed))

    print(f"BAT + pooled axis-4 nodes ({len(bat_available + pooled_nodes)} nodes)...")
    results.append(run_variant(wide_resid[bat_available + pooled_nodes], labels, "BAT_plus_pooled_axis4", seed))

    report = pd.DataFrame(results)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "bat_only_comparison_report.csv", index=False)
    print(f"\nWrote {OUT_DIR / 'bat_only_comparison_report.csv'}")
    print(report)
    return report


if __name__ == "__main__":
    run_bat_comparisons()
