"""Build and verify the animal x tissue sample map for OSD-457, per
PROJECT_PROTOCOL.md's tissue tiering (Phase 0/1). The fundamental unit is
one mouse x one tissue; repeated tissues always stay linked to the same
mouse (Source Name in the ISA runsheet).
"""
from pathlib import Path

import pandas as pd

PRIMARY_TISSUES = ["Spleen", "Cerebrum", "Liver", "Temporal Bone", "brown adipose tissue", "white adipose tissue"]
EXTENDED_TISSUES = ["Kidney", "Mandibular bone"]
ALL_TISSUES = PRIMARY_TISSUES + EXTENDED_TISSUES
EXCLUDED_TISSUES = ["thymus"]  # bone marrow is not part of OSD-457 at all


def load_runsheet(path: str = "data/raw/OSD-457/runsheet.csv") -> pd.DataFrame:
    df = pd.read_csv(path)
    df = df.rename(
        columns={
            "Factor Value[Genotype]": "genotype",
            "Factor Value[Spaceflight]": "flight",
            "Factor Value[Tissue]": "tissue",
            "Source Name": "mouse",
        }
    )
    return df[["Sample Name", "mouse", "genotype", "flight", "tissue"]]


def build_sample_map(df: pd.DataFrame, tissues: list[str] = ALL_TISSUES) -> pd.DataFrame:
    """One row per mouse x tissue, restricted to the given tissues."""
    sub = df[df["tissue"].isin(tissues)].copy()
    sample_map = sub.pivot_table(
        index=["mouse", "genotype", "flight"],
        columns="tissue",
        values="Sample Name",
        aggfunc="first",
    ).reset_index()
    return sample_map


def verify(df: pd.DataFrame, sample_map: pd.DataFrame, tissues: list[str] = ALL_TISSUES) -> dict:
    """Sanity checks required before any downstream analysis."""
    report = {}

    per_mouse_labels = df.groupby("mouse")[["genotype", "flight"]].nunique()
    inconsistent = per_mouse_labels[(per_mouse_labels["genotype"] > 1) | (per_mouse_labels["flight"] > 1)]
    if len(inconsistent):
        raise ValueError(f"Mice with inconsistent genotype/flight labels across tissues:\n{inconsistent}")
    report["n_mice"] = sample_map["mouse"].nunique()
    report["genotype_counts"] = sample_map.drop_duplicates("mouse")["genotype"].value_counts().to_dict()
    report["flight_counts"] = sample_map.drop_duplicates("mouse")["flight"].value_counts().to_dict()

    coverage = {t: int(sample_map[t].notna().sum()) for t in tissues if t in sample_map.columns}
    report["tissue_coverage"] = coverage
    thin = {t: n for t, n in coverage.items() if n < report["n_mice"]}
    report["thin_tissues"] = thin
    return report


def main():
    df = load_runsheet()
    sample_map = build_sample_map(df)
    report = verify(df, sample_map)

    out_dir = Path("data_manifest")
    out_dir.mkdir(parents=True, exist_ok=True)
    sample_map.to_csv(out_dir / "animal_by_tissue_matrix.csv", index=False)

    print(f"{report['n_mice']} mice; genotype {report['genotype_counts']}; flight {report['flight_counts']}")
    print("Tissue coverage:", report["tissue_coverage"])
    print("Thin tissues (< full n):", report["thin_tissues"])
    print(f"Wrote {out_dir / 'animal_by_tissue_matrix.csv'}")


if __name__ == "__main__":
    main()
