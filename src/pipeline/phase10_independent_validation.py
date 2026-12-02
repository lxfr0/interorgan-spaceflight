"""DEPRECATED as an analytical pipeline, 2026-07-21. This module is a
limited, superseded metadata audit only -- kept for its historical record
of the OSDR-ISA-route findings (see docstring correction below), not as
the path to independent validation.

The actual GSE295428 replication pipeline is:
  - src/replication/gse295428_metadata_audit.py (Stage 2: real sample manifest, built
    directly from GEO's own SOFT metadata, not OSDR's ISA API)
  - config/gse295428_replication_spec.json (Stage 1: the frozen spec)
  - src/replication/gse295428_replication.py (Stages 3-6: download, pseudobulk,
    scoring, primary test, sensitivity analyses)
Use those, not this file, for anything beyond historical reference.

---

Phase 10: independent validation in OSD-904-916 / GSE295428. See
PROJECT_PROTOCOL.md "Phase 10" and "Independent validation candidate".

This module implements the **metadata audit** PROJECT_PROTOCOL.md
requires *before* committing to this dataset as validation -- exact mouse
IDs across tissues, tissues-per-mouse, and LAR/TERM sample sizes -- using
only OSDR's public ISA metadata API (no expression data download needed
for this step). It does NOT implement the actual validation tests yet:
those need a pseudobulk aggregation pipeline, which does not exist in
this repo. Running this module's `audit()` is safe and real; the
`run_validation_hierarchy()` stub at the bottom refuses to execute until
that pipeline exists.

**Correction, 2026-07-21**: this audit only queries the 13 hardcoded
`OSD_IDS` (904-916) via OSDR's per-accession ISA metadata API, and this
narrower route is where the "miRNA-dominated" and "no bone tissue"
findings below come from -- they describe *these 13 OSDR accessions
specifically*, not the underlying GEO deposit. A direct check of GEO
accession GSE295428 (the companion deposit for the same mission) found
229 samples across 28 organs/tissues, including bone, marrow, and
skeletal stem cells, with a scRNA-seq-only assay type and raw/processed
MTX/TSV matrices already available (`GSE295428_RAW.tar`, 3.7 GB) --
no FASTQ-to-matrix pipeline needed if that deposit is used directly
instead of going through these 13 OSD IDs. Whether the additional ~15
tissues live under different, not-yet-added OSD accession numbers or are
only mirrored to GEO directly has not been determined. The audit()
findings below remain accurate for the narrow 904-916 route; they should
not be read as characterizing GSE295428 as a whole, and the recommended
next step is fetching GSE295428 directly rather than extending this
per-OSD-ID audit.
"""

__author__ = "Alexander Rahman"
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

    print("\nCompatibility with MHU-3 primary tissues, within this script's 13 hardcoded OSD_IDS "
          "(904-916) only: no bone tissue is among them (bone-linked confirmatory nodes cannot be "
          "validated via this narrow route). This does NOT mean bone tissue is absent from the "
          "broader GSE295428 GEO deposit for the same mission -- a direct check of that deposit "
          "(2026-07-21) found bone, marrow, and skeletal stem cell samples among its 28 organs/ "
          "tissues; see the module docstring. White adipose is split across 3 depots (SCAT/GAT/MAT) "
          "vs. this project's single generic white-adipose-tissue node -- an explicit depot-matching "
          "choice is still needed before Phase 10 proper.")
    print("mRNA/pseudobulk availability via this OSDR ISA route specifically: the OSD file listings "
          "for these 13 accessions expose raw scRNA-seq/miRNA-seq FASTQ, not a processed matrix -- a "
          "pseudobulk aggregation pipeline would need to be built from FASTQ to use this route. The "
          "GEO deposit GSE295428 already provides processed MTX/TSV matrices directly and does not "
          "require this FASTQ-level pipeline; using it instead of this ISA route is the recommended "
          "path (see module docstring).")
    print("\nNOTE (this script's 13-OSD-ID route only, not GSE295428 as a whole): the sample counts "
          "above (47-68 mice/tissue, 749 rows total) are far larger than the ~16 mice (4 flight + 4 "
          "ground, x2 ages) the GEO series summary describes for the single-cell RNA-seq arm within "
          "these 13 accessions -- meaning these particular ISA sample sheets are dominated by another "
          "assay's samples (not confirmed as scRNA-seq for most rows). This finding is specific to "
          "querying OSD-904-916 via OSDR's ISA API; it was previously mis-stated in this project's own "
          "documentation as a general property of the underlying dataset, which the direct GSE295428 "
          "check (docstring) contradicts. Before building anything on this specific 13-OSD-ID route, "
          "confirm each row's assay-type field, and prefer fetching GSE295428 directly instead.")
    return audited_clean


def run_validation_hierarchy(*args, **kwargs):
    raise SystemExit(
        "This stub is superseded -- do not build it out. The real pipeline is "
        "src/replication/gse295428_replication.py (see this module's deprecation notice at "
        "the top of the file), driven by config/gse295428_replication_spec.json."
    )


if __name__ == "__main__":
    audit()
