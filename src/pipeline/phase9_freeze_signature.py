"""Phase 9: freeze the discovery signature before opening OSD-904-916.
See PROJECT_PROTOCOL.md "Phase 9". Assembles everything that needs to be
locked -- pathway memberships, tissue mappings, the dysregulation-score
weights, network/axis results, factor loadings, expected directions, and
acceptance criteria -- into one manifest, from whatever Phase 4-7 result
files already exist. Does not fabricate results for phases not yet run;
missing pieces are reported as missing, not filled in.

Run this only after Phase 4 has passed its gate and Phase 5-7 have been
run for real -- freezing a signature before that would violate
PROJECT_PROTOCOL.md's own "no retraining/no re-selecting after looking at
results" rule in the other direction (freezing something not yet
validated).
"""

__author__ = "Alexander Rahman"
import json
from datetime import date
from pathlib import Path

import pandas as pd

CONFIRMATORY_CONFIG = Path("config/confirmatory_nodes.json")
RESULTS = {
    "phase4_gate": Path("results/coordination/phase4_gate_summary.csv"),
    "phase5_global_network": Path("results/coordination/phase5_global_network_summary.csv"),
    "phase6_axes": Path("results/coordination/phase6_axis_tests.csv"),
    "phase7_factors": Path("results/latent_factors/phase7_factor_report.csv"),
}
OUT_PATH = Path("results/validation/frozen_signature.json")


def load_if_exists(path: Path):
    if not path.exists():
        return None
    return pd.read_csv(path, index_col=0 if path.stem == "phase4_gate_summary" else None).squeeze()


def run_phase9() -> dict:
    manifest = {
        "frozen_on": str(date.today()),
        "confirmatory_nodes": json.loads(CONFIRMATORY_CONFIG.read_text()),
        "results": {},
        "missing": [],
    }
    for name, path in RESULTS.items():
        result = load_if_exists(path)
        if result is None:
            manifest["missing"].append(name)
        else:
            manifest["results"][name] = result.to_dict() if hasattr(result, "to_dict") else result

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(manifest, indent=1, default=str))

    print(f"Wrote {OUT_PATH}")
    if manifest["missing"]:
        print(f"NOT fully frozen -- missing: {manifest['missing']}. Run those phases before treating this as final.")
    else:
        print("All Phase 4-7 results present. Review results/validation/frozen_signature.json before opening OSD-904-916 (Phase 10).")
    return manifest


if __name__ == "__main__":
    run_phase9()
