"""Regenerates paper/figures/human_master_cross_dataset_validation.png (Fig. 8).

Rebuilt after a review caught that the previous 5-bucket tally ("4 support,
4 unexpected, 1 ambiguous") treated non-significant P=0.125 results (the
mathematical floor at N=4 astronauts) as equivalent to a genuinely adjusted,
significant result (the plasma cholesterol finding). This version uses the
7-category breakdown derived directly from
results/human_validation/master_cross_dataset_factor_validation_table.csv's
own verdict column, which keeps those distinctions explicit. No source script
for the original figure was found in this repository; this is a new one,
written to reproduce its look (horizontal bar chart, counts labeled) while
fixing the bucketing.

Run directly:
    python src/figures/plot_human_validation_tally.py
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

TABLE_PATH = Path("results/human_validation/master_cross_dataset_factor_validation_table.csv")
OUT_PATH = Path("paper/figures/human_master_cross_dataset_validation.png")


def bucket(verdict: str) -> str:
    v = verdict.lower()
    if "pseudoreplicated test" in v or "not presented as astronaut-level evidence" in v:
        return "STAT1 T-cell rows\n(unverified replication unit)"
    if "nominal only" in v:
        return "Nominal only\n(fails within-script BH correction)"
    if "null" in v or "no consistent direction" in v:
        return "Null / not significant"
    if "strongest human evidence" in v:
        return "Adjusted, direction-consistent\n(plasma cholesterol)"
    if "opposite of a simple" in v or ("real signal" in v and "opposite" in v):
        return "Adjusted, directionally unexpected\n(plasma pyruvate)"
    if "supports (4/4" in v:
        return "Non-significant, direction-consistent\n(serum VEGFD, P=0.125)"
    if "directionally unexpected (4/4" in v:
        return "Non-significant, unexpected direction\n(each P=0.125)"
    raise ValueError(f"Unbucketed verdict: {verdict}")


def build_tally() -> pd.DataFrame:
    df = pd.read_csv(TABLE_PATH)
    df["category"] = df["verdict"].map(bucket)
    counts = df["category"].value_counts()
    order = [
        "Nominal only\n(fails within-script BH correction)",
        "Null / not significant",
        "Adjusted, direction-consistent\n(plasma cholesterol)",
        "Adjusted, directionally unexpected\n(plasma pyruvate)",
        "STAT1 T-cell rows\n(unverified replication unit)",
        "Non-significant, direction-consistent\n(serum VEGFD, P=0.125)",
        "Non-significant, unexpected direction\n(each P=0.125)",
    ]
    counts = counts.reindex(order).fillna(0).astype(int)
    assert counts.sum() == 43, f"Expected 43 total, got {counts.sum()}"
    return counts


def plot(counts: pd.DataFrame) -> None:
    colors = {
        "Nominal only\n(fails within-script BH correction)": "#d97706",
        "Null / not significant": "#9ca3af",
        "Adjusted, direction-consistent\n(plasma cholesterol)": "#15803d",
        "Adjusted, directionally unexpected\n(plasma pyruvate)": "#9a3412",
        "STAT1 T-cell rows\n(unverified replication unit)": "#0e7490",
        "Non-significant, direction-consistent\n(serum VEGFD, P=0.125)": "#86efac",
        "Non-significant, unexpected direction\n(each P=0.125)": "#fdba74",
    }

    fig, ax = plt.subplots(figsize=(11, 6.5))
    labels = counts.index.tolist()
    values = counts.values
    y = range(len(labels))
    ax.barh(y, values, color=[colors[l] for l in labels])
    ax.set_yticks(list(y))
    ax.set_yticklabels(labels, fontsize=10)
    ax.invert_yaxis()
    for yi, v in zip(y, values):
        ax.text(v + 0.3, yi, str(v), va="center", fontsize=12, fontweight="bold")
    ax.set_xlabel("Number of dataset x tissue x marker/module tests (43 total)", fontsize=11)
    ax.set_xlim(0, 25)
    ax.set_title(
        "Cross-dataset human validation of mouse Factor1/Factor2 signatures\n"
        "(43 tests across 5 datasets; only 1 is adjusted-significant\nand direction-consistent)",
        fontsize=13, fontweight="bold",
    )
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PATH, dpi=150, facecolor="white")
    plt.close(fig)
    print("Wrote", OUT_PATH)


if __name__ == "__main__":
    counts = build_tally()
    print(counts.to_string())
    plot(counts)
