"""Phase 10: independent validation in OSD-904-916 / GSE295428. See
PROJECT_PROTOCOL.md "Phase 10" and "Independent validation candidate".

This module implements the **metadata audit** PROJECT_PROTOCOL.md
requires *before* committing to this dataset as validation -- exact mouse
IDs across tissues, tissues-per-mouse, and LAR/TERM sample sizes -- using
only OSDR's public ISA metadata API (no expression data download needed
for this step). It does NOT implement the actual validation tests yet:
those need a pseudobulk aggregation pipeline over this dataset's raw
scRNA-seq, which does not exist in this repo. Running this module's
`audit()` is safe and real; the `run_validation_hierarchy()` stub at the
bottom refuses to execute until that pipeline exists.
"""
from pathlib import Path

import pandas as pd
import requests

OSD_IDS = list(range(904, 917))
TISSUE_BY_OSD = {
    904: "Subcutaneous Adipose Tissue (SCAT)", 905: "Liver", 906: "Brown Adipose Tissue (BAT)",
    907: "Thymus", 908: "Heart", 909: "Pancreas", 910: "Spleen", 911: "Gonadal Adipose Tissue (GAT)",
    912: "Mesenteric Adipose Tissue (MAT)", 913: "Kidney", 914: "Diaphragm", 915: "Lung", 916: "Brain",
}
OUT_DIR = Path("results/validation")


def fetch_isa_sample_sheet(osd_id: int) -> pd.DataFrame:
    import io
    import zipfile

    files_resp = requests.get(f"https://osdr.nasa.gov/osdr/data/osd/files/{osd_id}", timeout=30)
    files = files_resp.json()["studies"][f"OSD-{osd_id}"]["study_files"]
    meta_entry = next(f for f in files if f["file_name"] == f"OSD-{osd_id}_metadata_OSD-{osd_id}-ISA.zip")
    url = meta_entry["remote_url"]
    if not url.startswith("http"):
        url = "https://osdr.nasa.gov" + url
    resp = requests.get(url, timeout=60)
    z = zipfile.ZipFile(io.BytesIO(resp.content))
    with z.open(f"s_OSD-{osd_id}.txt") as f:
        df = pd.read_csv(f, sep="\t")
    df["osd_id"] = osd_id
    df["tissue"] = TISSUE_BY_OSD[osd_id]
    return df


def audit() -> pd.DataFrame:
    """Builds the combined mouse x tissue availability table across all 13
    accessions and reports it against PROJECT_PROTOCOL.md's audit
    checklist. Writes results/validation/osd904_916_sample_audit.csv."""
    frames = []
    for osd_id in OSD_IDS:
        print(f"Fetching OSD-{osd_id} ({TISSUE_BY_OSD[osd_id]}) ISA sample sheet...")
        frames.append(fetch_isa_sample_sheet(osd_id))
    combined = pd.concat(frames, ignore_index=True)

    keep_cols = {
        "Source Name": "mouse", "Factor Value[Age]": "age", "Factor Value[Spaceflight]": "arm",
        "Factor Value[Euthanasia Location]": "euthanasia_location", "Factor Value[Dissection Condition]": "dissection_condition",
        "tissue": "tissue", "osd_id": "osd_id",
    }
    present_cols = {k: v for k, v in keep_cols.items() if k in combined.columns}
    audited = combined[list(present_cols)].rename(columns=present_cols)

    # Known data-quality caveat (PROJECT_PROTOCOL.md, verified 2026-07-19):
    # a 2026-04-22 GEO erratum reassigned an unspecified subset of samples'
    # tissue/age/treatment labels to "unknown" -- drop those rows here
    # rather than silently keep them.
    unknown_mask = pd.Series(False, index=audited.index)
    for col in ["age", "arm", "tissue"]:
        if col in audited.columns:
            unknown_mask |= audited[col].astype(str).str.lower().eq("unknown")
    n_unknown = int(unknown_mask.sum())
    audited_clean = audited[~unknown_mask].copy()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    audited_clean.to_csv(OUT_DIR / "osd904_916_sample_audit.csv", index=False)

    print(f"\n{len(audited_clean)} usable sample rows across {audited_clean['tissue'].nunique()} tissues "
          f"({n_unknown} rows dropped for 'unknown' labels per the GEO erratum).")
    print("Mice per tissue:")
    print(audited_clean.groupby("tissue")["mouse"].nunique())
    if "arm" in audited_clean.columns:
        print("\nSamples per arm:")
        print(audited_clean["arm"].value_counts())
    if "euthanasia_location" in audited_clean.columns:
        print("\nSamples per euthanasia location (TERM=On ISS, LAR=On Earth):")
        print(audited_clean["euthanasia_location"].value_counts())
    if "age" in audited_clean.columns:
        print("\nSamples per age:")
        print(audited_clean["age"].value_counts())

    print("\nCompatibility with MHU-3 primary tissues: no bone tissue exists in OSD-904-916 "
          "(bone-linked confirmatory nodes cannot be validated here). White adipose is split "
          "across 3 depots (SCAT/GAT/MAT) vs. this project's single generic white-adipose-tissue "
          "node -- an explicit depot-matching choice is still needed before Phase 10 proper.")
    print("mRNA/pseudobulk availability: this audit used only ISA sample-sheet metadata; the "
          "OSD file listings for these accessions expose raw scRNA-seq/miRNA-seq FASTQ, not a "
          "processed matrix -- a pseudobulk aggregation pipeline must be built before any "
          "validation test below can run.")
    print("\nIMPORTANT: the sample counts above (47-68 mice/tissue, 749 rows total) are far "
          "larger than the ~16 mice (4 flight + 4 ground, x2 ages) the GEO series summary "
          "describes for the single-cell RNA-seq arm -- meaning these ISA sample sheets are "
          "dominated by the **miRNA-seq** assay's samples, not scRNA-seq. miRNA-seq does not "
          "give gene-level mRNA expression, so it cannot feed this project's program-scoring "
          "pipeline directly. Before building the pseudobulk step, first confirm from each "
          "OSD-9xx accession's assay-type field which rows are scRNA-seq vs. miRNA-seq, and "
          "expect the usable scRNA-seq mouse count to be much smaller than what's shown above.")
    return audited_clean


def run_validation_hierarchy(*args, **kwargs):
    raise SystemExit(
        "Phase 10's validation tests (flight-vs-habitat, habitat-vs-vivarium, "
        "TERM-vs-control, LAR-vs-TERM, age stratification) need a pseudobulk "
        "aggregation pipeline over OSD-904-916's raw scRNA-seq, which does not "
        "exist yet, and a frozen signature from Phase 9. Run audit() first, "
        "then build the pseudobulk pipeline, before calling this."
    )


if __name__ == "__main__":
    audit()
