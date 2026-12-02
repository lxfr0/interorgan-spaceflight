"""Stage 2 of the GSE295428 locked Factor 1 replication: resolve the real
sample metadata before any expression analysis, and before writing
config/gse295428_replication_spec.json (that file does not exist yet --
this script's output is exactly what that spec will need to freeze).

Ground truth here is parsed directly from GEO's own SOFT family file
(NCBI GEO accession GSE295428), not from the paywalled Nature
Communications paper or from NASA OSDR's fragmented per-tissue OSD
accessions (904-916, 928, ...), which mirror only FASTQ files for this
study, not the processed 10x matrices GEO already provides.

Confirmed directly from `!Sample_growth_protocol_ch1` (identical string
repeated on every sample) and cross-tabulation of `!Sample_title` against
the `treatment`/`age` characteristics fields:

- 8 total mice, not 16: 4 Flight + 4 Habitat Ground Control (HC), with
  2 mice per age group per arm (Flight-3mo, Flight-8mo, HC-3mo, HC-8mo).
  This supports an exact-permutation design (C(4,2)^2 = 36 age-preserving
  label arrangements) to be written into the (not-yet-created) spec.
- Sample titles use "HC" for the control arm and "LAR" for the
  spaceflight arm -- confirmed against the `treatment` characteristic
  field directly (e.g. GSM8947852, title "Limb Muscle, LAR, Mouse 1",
  treatment: spaceflight). This is NOT the "HGC vs VGC" naming
  inconsistency flagged from the paper text; there is no second,
  distinct ground-control arm in this dataset's own metadata. "LAR" is
  this dataset's title-code for the Flight/spaceflight arm, not a
  Vivarium Ground Control group.
- Mouse numbering (the "Mouse N" suffix in each title) is scoped per
  treatment arm, not globally unique across arms: "Mouse 1"/"Mouse 3"
  denote the two 3-month-old animals and "Mouse 2"/"Mouse 4" the two
  8-month-old animals, independently within each arm. The true unique
  animal key is therefore (treatment, mouse_num), not mouse_num alone.
- The April 2026 erratum reassigns tissue/age/treatment to "unknown"
  for a real subset of rows (48 of 229 here) -- these are dropped
  entirely below, not recovered from the free-text title even where the
  title superficially still shows a real-looking tissue name (e.g. all
  8 Spleen samples are unknown-flagged despite their titles clearly
  reading "Spleen, HC, Mouse 1" etc. -- confirmed unusable, not a
  parsing gap).

Run directly:
    python src/replication/gse295428_metadata_audit.py
"""

__author__ = "Alexander Rahman"
import re
from pathlib import Path

import pandas as pd

SOFT_PATH = Path("data/raw/GSE295428/GSE295428_family.soft")
OUT_DIR = Path("results/gse295428_replication")

TITLE_RE = re.compile(r"!Sample_title = (.+)")
TISSUE_RE = re.compile(r"tissue: (.+)")
AGE_RE = re.compile(r"age: (.+)")
TREATMENT_RE = re.compile(r"treatment: (.+)")
BATCH_RE = re.compile(r"batch: (.+)")
SEX_RE = re.compile(r"Sex: (.+)")
SOURCE_RE = re.compile(r"!Sample_source_name_ch1 = (.+)")
SUPP_RE = re.compile(r"!Sample_supplementary_file_\d+ = (.+)")
MOUSE_NUM_RE = re.compile(r"Mouse (\d+)")


def parse_family_soft(path: Path = SOFT_PATH) -> pd.DataFrame:
    text = path.read_text(encoding="utf-8", errors="replace")
    blocks = text.split("^SAMPLE = ")[1:]

    rows = []
    for block in blocks:
        gsm = block.split("\n", 1)[0].strip()
        title_m = TITLE_RE.search(block)
        title = title_m.group(1).strip() if title_m else None
        mouse_m = MOUSE_NUM_RE.search(title) if title else None
        supp_files = SUPP_RE.findall(block)

        # Position-anchored, not token-matched: title parts are always [..tissue.., arm,
        # "Mouse N"], but two things break a naive fixed-index or token-vocabulary parse:
        # (1) some titles have an extra spurious leading comma-split field, e.g. "Non,
        # meyloid Hippocampus, HC, Mouse 1" (a deposit-side mangling of "Non-myeloid
        # Hippocampus"); (2) this dataset's tissue abbreviation for Large Intestine is
        # itself "LAR", identical to the arm-code token for spaceflight, so titles like
        # "LAR, HC, Mouse 1" (tissue=Large_Intestine, arm=control) and "LAR, LAR, Mouse 4"
        # (tissue=Large_Intestine, arm=spaceflight) both occur, and searching for the
        # literal token "LAR" anywhere in the title cannot disambiguate tissue from arm.
        # Anchoring on the fixed "Mouse N" suffix and always reading the arm code from
        # the second-to-last comma-split field (with everything before it as the tissue
        # description) is robust to both. The structured `treatment`/`tissue` fields
        # above are what's actually used for filtering and statistics; `arm_code_from_title`
        # and `tissue_from_title` below are cross-check/display fields only.
        title_parts = title.split(", ") if title else []
        arm_from_title = title_parts[-2] if len(title_parts) >= 2 else None
        tissue_from_title = ", ".join(title_parts[:-2]) if len(title_parts) >= 3 else None

        rows.append({
            "gsm": gsm,
            "title": title,
            "source_name": (SOURCE_RE.search(block) or [None, None])[1] if SOURCE_RE.search(block) else None,
            "tissue": (TISSUE_RE.search(block).group(1).strip() if TISSUE_RE.search(block) else None),
            "age": (AGE_RE.search(block).group(1).strip() if AGE_RE.search(block) else None),
            "treatment": (TREATMENT_RE.search(block).group(1).strip() if TREATMENT_RE.search(block) else None),
            "sex": (SEX_RE.search(block).group(1).strip() if SEX_RE.search(block) else None),
            "batch_pool": (BATCH_RE.search(block).group(1).strip() if BATCH_RE.search(block) else None),
            "mouse_num": mouse_m.group(1) if mouse_m else None,
            "arm_code": arm_from_title,
            "tissue_from_title": tissue_from_title,
            "n_supplementary_files": len(supp_files),
            "supplementary_files": ";".join(supp_files),
        })
    df = pd.DataFrame(rows)
    return df


def build_manifest_and_audit() -> tuple[pd.DataFrame, pd.DataFrame]:
    df = parse_family_soft()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    df["is_unknown"] = (
        df["tissue"].astype(str).str.lower().eq("unknown")
        | df["age"].astype(str).str.lower().eq("unknown")
        | df["treatment"].astype(str).str.lower().eq("unknown")
    )
    # Unique animal key: mouse numbering is scoped per treatment arm (see
    # module docstring), not globally unique across Flight vs HC.
    df["animal_id"] = df["treatment"].astype(str) + "_mouse" + df["mouse_num"].astype(str)

    df.to_csv(OUT_DIR / "sample_manifest.csv", index=False)

    clean = df[~df["is_unknown"]].copy()
    n_dropped = int(df["is_unknown"].sum())

    audit_rows = []
    audit_rows.append({"check": "total_samples_in_geo_deposit", "value": len(df), "note": "GSE295428, all GSM records"})
    audit_rows.append({"check": "samples_dropped_unknown_label", "value": n_dropped, "note": "2026-04-22 GEO erratum; tissue/age/treatment all reassigned to 'unknown' for these rows, excluded"})
    audit_rows.append({"check": "samples_usable_after_exclusion", "value": len(clean), "note": ""})
    audit_rows.append({"check": "distinct_animals_total", "value": clean["animal_id"].nunique(), "note": "expected 8 (4 Flight + 4 HC, 2 per age per arm)"})
    for (treatment, age), sub in clean.groupby(["treatment", "age"]):
        audit_rows.append({
            "check": f"animals_in_stratum[{treatment},{age}]",
            "value": sub["animal_id"].nunique(),
            "note": f"animal_ids={sorted(sub['animal_id'].unique())}",
        })
    audit_rows.append({"check": "distinct_tissues_clean", "value": clean["tissue"].nunique(), "note": sorted(clean["tissue"].unique())})
    audit_rows.append({
        "check": "arm_code_to_treatment_mapping",
        "value": str(clean.groupby("arm_code")["treatment"].unique().to_dict()),
        "note": "confirms title arm-code (HC/LAR) maps cleanly onto the treatment characteristic field",
    })
    skin_n = int((clean["tissue"] == "Skin").sum())
    audit_rows.append({"check": "skin_samples_clean_count", "value": skin_n, "note": "not excluded by default; flagged for review"})

    audit = pd.DataFrame(audit_rows)
    audit.to_csv(OUT_DIR / "metadata_audit.csv", index=False)

    # Tissue-completeness table: every tissue that appears in ANY sample (including
    # those wholly lost to the unknown-label erratum, e.g. Spleen), not just the
    # tissues that happen to survive with clean rows -- so a fully-wiped tissue is
    # visible as a 0-row entry rather than silently absent from the output. Grouped
    # by the position-anchored `tissue_from_title` (robust to the Large-Intestine/LAR
    # abbreviation collision and the "Non, meyloid X" mangled titles), not the
    # structured `tissue` field alone, since that field is exactly what's missing
    # for the fully-wiped tissues this table exists to surface.
    completeness_rows = []
    for tissue_title, sub_all in df.groupby("tissue_from_title"):
        sub_clean = clean[clean.index.isin(sub_all.index)]
        completeness_rows.append({
            "tissue_title": tissue_title,
            "n_total_samples": len(sub_all),
            "n_usable_samples": len(sub_clean),
            "n_distinct_animals_usable": sub_clean["animal_id"].nunique(),
            "complete_8_of_8": sub_clean["animal_id"].nunique() == 8,
        })
    completeness = pd.DataFrame(completeness_rows).sort_values("n_usable_samples")
    completeness.to_csv(OUT_DIR / "tissue_completeness.csv", index=False)

    print(f"Parsed {len(df)} total GEO samples; {n_dropped} dropped for 'unknown' labels; {len(clean)} usable.")
    print(f"Distinct animals (clean): {clean['animal_id'].nunique()} (expected 8)")
    print("\nAnimals per (treatment, age) stratum:")
    print(clean.groupby(["treatment", "age"])["animal_id"].nunique())
    print("\nArm-code -> treatment mapping (title code vs. characteristics field), token-matched:")
    print(clean.groupby("arm_code")["treatment"].unique())
    print(f"\nDistinct clean tissues ({clean['tissue'].nunique()}):")
    print(sorted(clean["tissue"].unique()))
    print("\nTissue completeness (incomplete/zero tissues shown first):")
    print(completeness.to_string(index=False))
    print(f"\nWrote {OUT_DIR / 'sample_manifest.csv'} ({len(df)} rows)")
    print(f"Wrote {OUT_DIR / 'metadata_audit.csv'} ({len(audit)} rows)")
    print(f"Wrote {OUT_DIR / 'tissue_completeness.csv'} ({len(completeness)} rows)")
    return df, audit


if __name__ == "__main__":
    build_manifest_and_audit()
