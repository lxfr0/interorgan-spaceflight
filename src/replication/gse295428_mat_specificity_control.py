"""LOCKED, EXPLORATORY -- MAT specificity control, per
config/gse295428_composition_activation_amendment1_hepatocyte_sensitivity.json's
'mat_specificity_control' section. Runs the IDENTICAL sub-analysis A design
(liver cell-type localization: per-liver-cell-type Hypoxia score vs. a fixed
whole-tissue NFKB1_RELA score, same 6 eligible Liver cell types, same
covariates, same genuine Freedman-Lane + genuine LOMO) with MAT substituted
for GAT as the outcome tissue. Run and reported regardless of outcome, as a
specificity control (does the hepatocyte signal generalize to a third WAT
depot, or is it GAT-specific) -- not a new discovery search, and not gated
on whether the GAT-specific sensitivity battery passed.

Reuses determine_eligible_categories/load_alltypes_pseudobulk/
generic_freedman_lane_with_lomo/holm_within_family unchanged from
gse295428_composition_activation_analysis.py.

Do NOT add this analysis, or any number from it, to any manuscript file.

Run directly:
    python src/replication/gse295428_mat_specificity_control.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from replication.gse295428_composition_activation_analysis import (
    IN_DIR, OUT_DIR, determine_eligible_categories, generic_freedman_lane_with_lomo,
    holm_within_family, load_alltypes_pseudobulk, safe_name,
)
from replication.gse295428_liver_wat_crossmission_test import load_gene_lists, load_tissue_counts, score_gene_set_ssgsea

MANIFEST_PATH = Path("results/gse295428_replication/sample_manifest.csv")


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()
    manifest = pd.read_csv(MANIFEST_PATH)
    liver_cov = manifest.drop_duplicates("animal_id").set_index("animal_id")

    mat_counts = load_tissue_counts("MAT")
    mat_nfkb_score = score_gene_set_ssgsea(mat_counts, nfkb_genes, "NFKB1_RELA_targets")

    eligible = determine_eligible_categories("Liver")
    print(f"=== MAT specificity control: Liver cell types vs. whole-MAT NFKB1_RELA ===")
    print(f"Eligible Liver cell types: {eligible}")
    print(f"Reference (already reported, not re-tested): whole-tissue Liver Hypoxia vs whole-MAT NFKB1_RELA r=-0.185, P=0.405")

    results = {}
    for ct in eligible:
        pb = load_alltypes_pseudobulk("Liver", ct)
        hyp_score = score_gene_set_ssgsea(pb, hypoxia_genes, "Hypoxia")
        common = sorted(set(hyp_score.index) & set(mat_nfkb_score.index))
        if len(common) < 5:
            results[ct] = {"skipped": "fewer than 5 common animals"}
            continue
        cov_df = pd.DataFrame({
            "is_spaceflight": (liver_cov.loc[common, "treatment"] == "spaceflight").astype(float).values,
            "age": liver_cov.loc[common, "age"].astype(float).values,
        }, index=common)
        x_arr, y_arr = hyp_score.loc[common].values, mat_nfkb_score.loc[common].values
        r = generic_freedman_lane_with_lomo(x_arr, y_arr, cov_df, common)
        null_t = r.pop("_null_t")
        safe = safe_name(ct)
        pd.DataFrame({
            "animal_id": common, "liver_cell_type": ct, "wat_tissue": "MAT",
            "liver_celltype_hypoxia_score": x_arr, "mat_nfkb1_rela_whole_tissue_score": y_arr,
            "is_spaceflight": cov_df["is_spaceflight"].values, "age": cov_df["age"].values,
            "liver_celltype_hypoxia_residual": r.pop("x_residual"),
            "mat_nfkb1_rela_residual": r.pop("y_residual"),
        }).to_csv(OUT_DIR / f"liver_localization_{safe}_vs_MAT_per_animal.csv", index=False)
        np.save(OUT_DIR / f"liver_localization_{safe}_vs_MAT_permutation_null.npy", null_t)
        results[ct] = r
        print(f"  {ct}: n={r['n_animals']}, r={r['r']:.4f}, one_sided(neg) P={r['one_sided_p_negative']:.4f}, "
              f"LOMO range {r['leave_one_animal_out']['r_range']}, {r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")

    holm_within_family(results, "LiverLocalization/MAT")

    report = {
        "purpose": "Specificity control: does the hepatocyte/GAT-style signal generalize to MAT (a third WAT depot), regardless of outcome",
        "reference_whole_tissue": "Liver Hypoxia vs whole-MAT NFKB1_RELA r=-0.185, P=0.405 (already reported, not re-tested)",
        "eligible_liver_cell_types": eligible,
        "results": results,
    }
    out_path = OUT_DIR / "mat_specificity_control_report.json"
    out_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {out_path}")
    return report


if __name__ == "__main__":
    main()
