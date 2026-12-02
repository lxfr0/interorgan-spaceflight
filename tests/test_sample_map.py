"""Minimal real unit tests -- Phase 11 reproducibility stub is otherwise
placeholder (see README "Status"), but these actually run and check real
invariants this project depends on."""

__author__ = "Alexander Rahman"
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from common.sample_map import ALL_TISSUES, PRIMARY_TISSUES, build_sample_map, verify


def _fake_runsheet() -> pd.DataFrame:
    rows = []
    for i in range(1, 4):
        for tissue in PRIMARY_TISSUES:
            rows.append({"Sample Name": f"S{i}_{tissue}", "mouse": f"M{i:02d}", "genotype": "Wild Type", "flight": "Space Flight", "tissue": tissue})
    return pd.DataFrame(rows)


def test_build_sample_map_one_row_per_mouse():
    df = _fake_runsheet()
    sm = build_sample_map(df, tissues=PRIMARY_TISSUES)
    assert sm["mouse"].nunique() == 3
    assert len(sm) == 3  # one row per mouse, not per mouse-tissue


def test_verify_raises_on_inconsistent_labels():
    df = _fake_runsheet()
    # flip only one of M01's tissue rows so the mouse has two different
    # flight labels across its own tissues -- a genuine identity conflict
    one_row = df[(df["mouse"] == "M01") & (df["tissue"] == PRIMARY_TISSUES[0])].index
    df.loc[one_row, "flight"] = "Ground control"
    sm = build_sample_map(df, tissues=PRIMARY_TISSUES)
    with pytest.raises(ValueError):
        verify(df, sm, tissues=PRIMARY_TISSUES)


def test_verify_flags_thin_tissue_coverage():
    df = _fake_runsheet()
    df = df[~((df["mouse"] == "M01") & (df["tissue"] == "Kidney"))] if "Kidney" in ALL_TISSUES else df
    # drop one mouse's Spleen row to create a thin tissue
    df = df[~((df["mouse"] == "M01") & (df["tissue"] == "Spleen"))]
    sm = build_sample_map(df, tissues=PRIMARY_TISSUES)
    report = verify(df, sm, tissues=PRIMARY_TISSUES)
    assert report["thin_tissues"].get("Spleen") == 2
