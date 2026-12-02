"""LOCKED, EXPLORATORY -- re-run of gse295428_celltype_localization.py using
Grandke et al.'s own published cell-type annotations (CellOntology_Name, from
their Figshare-deposited annotated Seurat objects) instead of this project's
marker-panel classifier, per the same
config/gse295428_celltype_localization_spec.json (SCAT primary, GAT
secondary, Holm-corrected within each tissue's family). Reuses the exact same
genuine-Freedman-Lane + genuine-LOMO machinery via test_one_celltype(),
residualize(), and genuine_lomo_celltype() imported unchanged from the
marker-panel version -- only the pseudobulk INPUT changes.

Two of the original spec's three categories map cleanly onto real annotations:
    macrophage_monocyte <- CellOntology_Name == "Macrophages/Monocytes"
    lymphoid            <- CellOntology_Name in {B cell, T cell, natural killer cell}
The third, "adipocyte", has NO corresponding CellOntology_Name value in either
SCAT or GAT -- confirmed by inspecting both objects directly (see
src/r/inspect_seurat_object.R output): neither tissue's real annotation ever
assigns a cell to an adipocyte category, consistent with the well-known
technical difficulty of capturing intact mature adipocytes in droplet
scRNA-seq (they lyse under the shear/pressure of droplet generation and are
typically absent from the stromal-vascular-fraction preps these atlases are
built from). "mesenchymal stem cell" (preadipocyte/stromal progenitor) is the
closest available population but is NOT the same cell type as a mature
adipocyte, so it is not silently substituted here -- this file runs only the
2 categories that have a genuine like-for-like match, pending a decision on
whether/how to use the progenitor category (already extracted to
celltype_pseudobulk_{tissue}_ALLTYPES_mesenchymal_stem_cell.csv if wanted).
The within-tissue Holm family is therefore 2 tests here, not 3 -- a mechanical
consequence of the missing category, not a chosen change to the correction.

Do NOT add this analysis, or any number from it, to any manuscript file.

Run directly (after src/r/extract_celltype_pseudobulk.R has produced the
celltype_pseudobulk_{tissue}_{category}.csv and celltype_cell_counts_{tissue}.csv
files under results/gse295428_replication/real_annotation_celltype/):
    python src/replication/gse295428_celltype_localization_real_annotations.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
from statsmodels.stats.multitest import multipletests

from replication.gse295428_celltype_localization import test_one_celltype
from replication.gse295428_liver_wat_crossmission_test import load_gene_lists, load_tissue_counts, score_gene_set_ssgsea

IN_DIR = Path("results/gse295428_replication/real_annotation_celltype")
# test_one_celltype() (imported below) is hardcoded to write its per-animal
# CSV and permutation-null .npy to gse295428_celltype_localization.OUT_DIR,
# i.e. results/gse295428_replication/ directly, not this file's own IN_DIR --
# left as-is rather than monkey-patching a locked/validated function. This
# script's own top-level report is written there too so the final outputs
# (report + per-animal CSVs + null arrays, all "_realannot"/"REAL_ANNOTATIONS"
# suffixed) stay together; only the raw R-extraction pseudobulk/cell-count
# CSVs live under the real_annotation_celltype/ subfolder.
OUT_DIR = Path("results/gse295428_replication")
SPEC_PATH = Path("config/gse295428_celltype_localization_spec.json")

REAL_ANNOTATION_CATEGORIES = ["macrophage_monocyte", "lymphoid"]

# test_one_celltype() (imported unchanged from the marker-panel version) writes
# its per-animal CSV/permutation-null files to *that module's* OUT_DIR using
# f"celltype_localization_{tissue}_{cell_type}_..." as the filename, and reads
# cell_count_rows via row[f"n_{cell_type}"]. Since these real-annotation runs
# reuse the same category names ("macrophage_monocyte", "lymphoid") as the
# marker-panel spec, calling it with the raw category name would silently
# overwrite the original marker-panel-based per-animal/null-array files. Every
# call below therefore uses this suffixed label instead -- distinct output
# filenames, same underlying data.
TEST_LABEL = {c: f"{c}_realannot" for c in REAL_ANNOTATION_CATEGORIES}


def load_celltype_pseudobulk(tissue: str, category: str) -> pd.DataFrame | None:
    path = IN_DIR / f"celltype_pseudobulk_{tissue}_{category}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path, index_col=0)
    return df


def load_cell_count_rows(tissue: str) -> list[dict]:
    long_df = pd.read_csv(IN_DIR / f"celltype_cell_counts_{tissue}.csv")
    long_df = long_df[long_df["category"].isin(REAL_ANNOTATION_CATEGORIES)]
    wide = long_df.pivot(index="animal_id", columns="category", values="n_cells")
    wide = wide.rename(columns={c: f"n_{TEST_LABEL[c]}" for c in wide.columns})
    rows = []
    for animal_id, row in wide.iterrows():
        d = {"tissue": tissue, "animal_id": animal_id}
        d.update(row.to_dict())
        rows.append(d)
    return rows


def run_tissue(tissue: str, liver_hypoxia_score: pd.Series, nfkb_genes: list[str], manifest: pd.DataFrame) -> dict:
    print(f"\n=== {tissue}: real-annotation cell-type pseudobulk (from Grandke et al. CellOntology_Name) ===")
    cell_count_rows = load_cell_count_rows(tissue)

    results = {}
    for cell_type in REAL_ANNOTATION_CATEGORIES:
        counts = load_celltype_pseudobulk(tissue, cell_type)
        print(f"\n--- {tissue} / {cell_type} (real annotation) ---")
        if counts is None:
            results[cell_type] = {"cell_type": cell_type, "skipped": "no pseudobulk file (no animal met the cell-count minimum)"}
            print(f"  {results[cell_type]}")
            continue
        r = test_one_celltype(tissue, TEST_LABEL[cell_type], counts, liver_hypoxia_score, nfkb_genes, manifest, cell_count_rows)
        results[cell_type] = r
        if r and "skipped" not in r:
            print(f"  n={r['n_animals']}, r={r['r']:.4f}, GENUINE Freedman-Lane one-sided(neg) P={r['one_sided_p_negative']:.4f}, "
                  f"two-sided P={r['two_sided_p']:.4f}, LOMO r range {r['leave_one_animal_out']['r_range']}, "
                  f"{r['leave_one_animal_out']['fraction_same_sign_as_full']*100:.1f}% same sign")
        else:
            print(f"  {r}")

    testable = {k: v for k, v in results.items() if v and "skipped" not in v}
    if testable:
        names = list(testable.keys())
        raw_p = [testable[n]["one_sided_p_negative"] for n in names]
        _, adj_p, _, _ = multipletests(raw_p, method="holm")
        for n, p in zip(names, adj_p):
            results[n]["holm_adjusted_p_within_tissue_family"] = float(p)
            print(f"  {tissue}/{n}: Holm-adjusted P (within {tissue}'s {len(names)}-cell-type real-annotation family) = {p:.4f}")

    return results


def main():
    hypoxia_genes, nfkb_genes = load_gene_lists()
    liver_counts = load_tissue_counts("Liver")
    liver_hypoxia_score = score_gene_set_ssgsea(liver_counts, hypoxia_genes, "Hypoxia")
    manifest = pd.read_csv(Path("results/gse295428_replication/sample_manifest.csv"))

    report = {
        "spec": str(SPEC_PATH),
        "primary_tissue": "SCAT", "secondary_tissue": "GAT",
        "annotation_source": "Grandke et al. published CellOntology_Name (Figshare private link, "
                              "not this project's marker-panel classifier)",
        "categories_tested": REAL_ANNOTATION_CATEGORIES,
        "adipocyte_category_note": "No CellOntology_Name value corresponds to 'adipocyte' in either SCAT or "
                                    "GAT's real annotation -- not run here. Closest available population is "
                                    "'mesenchymal stem cell' (preadipocyte/stromal progenitor, a different cell "
                                    "type), extracted separately to celltype_pseudobulk_{tissue}_ALLTYPES_"
                                    "mesenchymal_stem_cell.csv pending a decision on whether to test it.",
    }
    report["SCAT"] = run_tissue("SCAT", liver_hypoxia_score, nfkb_genes, manifest)
    report["GAT"] = run_tissue("GAT", liver_hypoxia_score, nfkb_genes, manifest)

    (OUT_DIR / "celltype_localization_REAL_ANNOTATIONS_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {OUT_DIR / 'celltype_localization_REAL_ANNOTATIONS_report.json'}")
    return report


if __name__ == "__main__":
    main()
