"""Shared validation helpers used by Phases 2-4: animal-level synchronized
permutation, mouse-level bootstrap, leave-one-mouse-out, and
leave-one-tissue-out sensitivity. See PROJECT_CHARTER.md "Permutation
scheme" and "Validation rules" -- mice are always the resampling unit,
never tissue-samples, so every helper here takes a list of mouse IDs and
resamples/permutes at that level, then reconstructs whichever
per-tissue rows belong to each mouse.
"""

__author__ = "Alexander Rahman"
import numpy as np
import pandas as pd


def mouse_labels(long_df: pd.DataFrame) -> pd.DataFrame:
    """One row per mouse with its (fixed, tissue-invariant) genotype/flight labels."""
    return long_df.drop_duplicates("mouse")[["mouse", "genotype", "flight"]].reset_index(drop=True)


def permute_labels(long_df: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Shuffle genotype x flight assignment across mice (keeping each mouse's
    own tissues together), for an animal-level synchronized permutation null."""
    labels = mouse_labels(long_df)
    shuffled = labels.sample(frac=1, random_state=rng.integers(1 << 31)).reset_index(drop=True)
    shuffled = shuffled.rename(columns={"genotype": "genotype", "flight": "flight"})
    mapping = dict(zip(labels["mouse"], shuffled["mouse"]))
    out = long_df.copy()
    out["mouse"] = out["mouse"].map(mapping)
    return out.merge(labels, on="mouse", suffixes=("_orig", ""))


def bootstrap_mice(mice: list[str], rng: np.random.Generator) -> list[str]:
    """One resample of mouse IDs, with replacement, same size as input."""
    return list(rng.choice(mice, size=len(mice), replace=True))


def leave_one_mouse_out(mice: list[str]):
    for held_out in mice:
        yield held_out, [m for m in mice if m != held_out]


def leave_one_tissue_out(tissues: list[str]):
    for held_out in tissues:
        yield held_out, [t for t in tissues if t != held_out]


def stability_fraction(bootstrap_estimates: list[float]) -> float:
    """Fraction of bootstrap replicates with the same sign as the observed
    (median) direction -- the charter's ">= 80% of mouse bootstraps" rule."""
    arr = np.asarray(bootstrap_estimates)
    sign = np.sign(np.median(arr))
    if sign == 0:
        return float(np.mean(arr == 0))
    return float(np.mean(np.sign(arr) == sign))
