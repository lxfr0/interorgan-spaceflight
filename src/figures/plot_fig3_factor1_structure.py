"""Regenerates paper/figures/fig3_factor1_structure.{pdf,png} -- the new
main Figure 3, replacing the retired mTORC1-focused figure (moved to
Supplementary Fig. S3; see plot_fig3_corrected.py). Shows what Factor 1
actually is and how robust it is, with no mTORC1 content: (a) tissue x
program correlation with Factor1 for its defining hypoxia/glycolysis/
cholesterol components, (b) the largest individual tissue-program
contributions to the Factor1 loading vector, (c) the per-mouse flight
separation itself, (d) recovery of Factor1 under tissue-exclusion and
preprocessing variants.

Run directly:
    python src/figures/plot_fig3_factor1_structure.py
"""

__author__ = "Alexander Rahman"
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from common.effect_size import pearson_r_ci

STATE_DIR = Path("results/state_matrix")
CONFIG_DIR = Path("config")
FIG_DIR = Path("paper/figures")

TISSUES = ["Spleen", "Cerebrum", "Liver", "Temporal_Bone", "brown_adipose_tissue", "white_adipose_tissue"]
TISSUE_DISPLAY = {
    "Spleen": "Spleen", "Cerebrum": "Cerebrum", "Liver": "Liver", "Temporal_Bone": "Temporal Bone",
    "brown_adipose_tissue": "Brown adipose", "white_adipose_tissue": "White adipose",
}
PROGRAM_ROWS = {
    "HIF1A (regulator)": ("regulator", "HIF1A"),
    "Glycolysis (Hallmark)": ("program", "HALLMARK::Glycolysis"),
    "SREBF2 (regulator)": ("regulator", "SREBF2"),
    "Cholesterol Homeostasis (Hallmark)": ("program", "HALLMARK::Cholesterol Homeostasis"),
    "Cholesterol Biosynthesis (Reactome)": ("program", "REACTOME::Cholesterol Biosynthesis R-HSA-191273"),
}


def fmt_p(p: float) -> str:
    return "P<0.0001" if p < 0.0001 else f"P={p:.4f}"


def fmt_q(q: float) -> str:
    return "q<0.0001" if q < 0.0001 else f"q={q:.4f}"


def short_program_label(program: str) -> str:
    label = re.sub(r"^(HALLMARK|REACTOME|GO)::", "", program)
    label = re.sub(r"\s+R-HSA-\d+$", "", label)
    label = re.sub(r"\s*\(GO:\d+\)$", "", label)
    return label


def add_panel_label(ax, label: str) -> None:
    """Place a lowercase bold panel label consistently at the upper left."""
    ax.text(-0.08, 1.10, label, transform=ax.transAxes, fontsize=12,
            fontweight="bold", ha="right", va="top", clip_on=False)


def load_data():
    factor_scores = pd.read_csv(STATE_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)
    qc_matrix = pd.read_csv(STATE_DIR / "organismal_state_matrix_qc_corrected.csv", index_col=0)
    regulators = pd.read_csv(STATE_DIR / "experiment16_expanded_regulator_scores.csv")
    loadings = pd.read_csv(STATE_DIR / "experiment8_mofa_loadings.csv", index_col=0)
    flight_tests = pd.read_csv(STATE_DIR / "experiment9_factor_flight_tests.csv")
    robustness = pd.read_csv(STATE_DIR / "experiment35_robustness_summary.csv")
    loto = pd.read_csv(STATE_DIR / "experiment36_leave_one_tissue_out.csv")
    categories = {name: info["category"] for name, info in json.loads((CONFIG_DIR / "secondary_atlas.json").read_text()).items()}
    return factor_scores, qc_matrix, regulators, loadings, flight_tests, robustness, loto, categories


def get_program_series(row_key: str, tissue: str, qc_matrix: pd.DataFrame, regulators: pd.DataFrame) -> pd.Series:
    kind, name = PROGRAM_ROWS[row_key]
    if kind == "program":
        col = f"{tissue}::SEC::{name}"
        return qc_matrix[col]
    regulator_tissue = tissue.replace("_", " ")
    sub = regulators[(regulators["regulator"] == name) & (regulators["tissue"] == regulator_tissue)]
    return sub.set_index("mouse")["score_z"]


def panel_a_composition_heatmap(ax, fig, factor1: pd.Series, qc_matrix: pd.DataFrame, regulators: pd.DataFrame):
    rows = list(PROGRAM_ROWS)
    r_mat = pd.DataFrame(index=rows, columns=TISSUES, dtype=float)
    p_mat = pd.DataFrame(index=rows, columns=TISSUES, dtype=float)
    for row_key in rows:
        for tissue in TISSUES:
            series = get_program_series(row_key, tissue, qc_matrix, regulators)
            common = series.index.intersection(factor1.index)
            r = series.loc[common].corr(factor1.loc[common])
            stat = pearson_r_ci(r, len(common))
            r_mat.loc[row_key, tissue] = r
            p_mat.loc[row_key, tissue] = stat["p"]

    flat_p = p_mat.values.flatten()
    flat_q = multipletests(flat_p, method="fdr_bh")[1]
    q_mat = pd.DataFrame(flat_q.reshape(p_mat.shape), index=p_mat.index, columns=p_mat.columns)

    im = ax.imshow(r_mat.values.astype(float), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(TISSUES)), [TISSUE_DISPLAY[t] for t in TISSUES], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(rows)), rows, fontsize=8)
    for i, row_key in enumerate(rows):
        for j, tissue in enumerate(TISSUES):
            if q_mat.loc[row_key, tissue] < 0.05:
                ax.text(j, i, "**", ha="center", va="center", fontsize=11, fontweight="bold")
            elif p_mat.loc[row_key, tissue] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=11, fontweight="bold")
    ax.set_title("Factor 1 program composition\n(Pearson r vs. Factor1 score, n=24 mice/tissue;\n* uncorrected P<0.05, ** BH q<0.05 across 30 cells)")
    add_panel_label(ax, "a")
    fig.colorbar(im, ax=ax, label="Pearson r", fraction=0.046)
    return r_mat, p_mat, q_mat


def panel_b_top_loadings(ax, loadings: pd.DataFrame, categories: dict):
    sub = loadings[["Factor1", "tissue"]].copy()
    sub["program"] = [idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index]
    sub["category"] = sub["program"].map(categories)
    sub["abs_loading"] = sub["Factor1"].abs()
    n_total = sub["Factor1"].notna().sum()
    top = sub.sort_values("abs_loading", ascending=False).head(15).sort_values("Factor1")
    top["label"] = [f"{TISSUE_DISPLAY.get(t, t)}: {short_program_label(p)}" for t, p in zip(top["tissue"], top["program"])]

    cats_present = list(dict.fromkeys(top["category"]))
    palette = plt.get_cmap("tab10").colors
    color_map = {c: palette[i % len(palette)] for i, c in enumerate(cats_present)}
    colors = [color_map[c] for c in top["category"]]

    ax.barh(top["label"], top["Factor1"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Factor1 loading")
    ax.set_title(f"Largest individual tissue-program\ncontributions to Factor1 (top 15 of {n_total} by |loading|)")
    add_panel_label(ax, "b")
    handles = [plt.Rectangle((0, 0), 1, 1, color=color_map[c]) for c in cats_present]
    ax.legend(handles, cats_present, fontsize=6.5, loc="lower right", title="Category", title_fontsize=6.5)
    ax.tick_params(axis="y", labelsize=7)


def panel_c_per_mouse(ax, factor_scores: pd.DataFrame, flight_tests: pd.DataFrame):
    p_factor1 = flight_tests.set_index("factor").loc["Factor1", "permutation_p"]
    q_all = multipletests(flight_tests["permutation_p"], method="fdr_bh")[1]
    q_factor1 = q_all[list(flight_tests["factor"]).index("Factor1")]

    style_map = {
        ("Ground control", "Wild Type"): dict(marker="o", color="tab:blue"),
        ("Ground control", "Nrf2KO"): dict(marker="s", color="tab:blue", facecolor="none"),
        ("Space Flight", "Wild Type"): dict(marker="o", color="tab:red"),
        ("Space Flight", "Nrf2KO"): dict(marker="s", color="tab:red", facecolor="none"),
    }
    rng = np.random.default_rng(0)
    x_map = {"Ground control": 0, "Space Flight": 1}
    for (flight, genotype), style in style_map.items():
        sub = factor_scores[(factor_scores["flight"] == flight) & (factor_scores["genotype"] == genotype)]
        x0 = x_map[flight]
        jitter = rng.uniform(-0.08, 0.08, size=len(sub))
        ax.scatter(np.full(len(sub), x0) + jitter, sub["Factor1"], s=90, marker=style["marker"],
                   edgecolors=style["color"], facecolors=style.get("facecolor", style["color"]),
                   linewidths=1.8, alpha=0.85, zorder=3)
    for flight, x0 in x_map.items():
        vals = factor_scores.loc[factor_scores["flight"] == flight, "Factor1"]
        ax.plot([x0 - 0.2, x0 + 0.2], [vals.mean(), vals.mean()], color="black", linewidth=2, zorder=4)

    ax.set_xticks([0, 1], ["Ground control\n(n=12)", "Spaceflight\n(n=12)"])
    ax.set_xlim(-0.5, 1.5)
    ax.axhline(0, color="grey", linewidth=0.5, linestyle=":")
    ax.set_ylabel("Factor1 score")
    ax.set_title("Factor1 scores differ by flight status\n(n=24 mice; all individuals shown)\n"
                 f"two-sided genotype-stratified permutation P={p_factor1:.4f}, BH q={q_factor1:.4f}")
    add_panel_label(ax, "c")
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="grey", markeredgecolor="black", label="Wild type"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="none", markeredgecolor="black", label="Nrf2-KO"),
    ]
    ax.legend(handles=handles, fontsize=8, loc="best")


def panel_d_robustness(ax, robustness: pd.DataFrame, loto: pd.DataFrame):
    rows = []
    rows.append({"label": "Full six-tissue (primary fit)", "r": 1.0, "p": 0.0065, "kind": "primary"})
    raw6 = robustness[(robustness["variant_comparison"] == "A_raw6_vs_B") & (robustness["target_factor_in_B"] == "Factor1")].iloc[0]
    rows.append({"label": "Unresidualized (raw, no QC adjustment)", "r": abs(raw6["loading_corr_to_B"]),
                 "p": raw6["genotype_stratified_flight_permutation_p"], "kind": "variant"})
    clean4 = robustness[(robustness["variant_comparison"] == "C_clean4_vs_B") & (robustness["target_factor_in_B"] == "Factor1")].iloc[0]
    rows.append({"label": "4 QC-clean tissues only", "r": abs(clean4["loading_corr_to_B"]),
                 "p": clean4["genotype_stratified_flight_permutation_p"], "kind": "variant"})
    loto_f1 = loto[loto["target_factor"] == "Factor1"].sort_values("excluded_tissue")
    for _, r in loto_f1.iterrows():
        rows.append({"label": f"Exclude {TISSUE_DISPLAY.get(r['excluded_tissue'], r['excluded_tissue'])}",
                     "r": abs(r["loading_corr"]), "p": np.nan, "kind": "loto"})

    df = pd.DataFrame(rows).iloc[::-1].reset_index(drop=True)
    colors = {"primary": "#166534", "variant": "#b45309", "loto": "#2563eb"}
    ax.barh(df["label"], df["r"], color=[colors[k] for k in df["kind"]])
    ax.axvline(0, color="black", linewidth=0.5)
    # Fixed annotation column (not offset from each bar's own tip): avoids text
    # colliding with tick labels for negative-going bars, a layout bug hit
    # repeatedly elsewhere in this project when text position depends on bar sign.
    ANNOT_X = 1.05
    ax.set_xlim(0, 2.3)  # provisional, tightened below once text extents are known
    for y, (_, row) in enumerate(df.iterrows()):
        txt = fmt_p(row["p"]) if pd.notna(row["p"]) else "not independently tested"
        ax.text(ANNOT_X, y, txt, va="center", ha="left", fontsize=7)

    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    max_text_x = max(
        ax.transData.inverted().transform((t.get_window_extent(renderer=renderer).x1, 0))[0]
        for t in ax.texts
    )
    ax.set_xlim(0, max_text_x * 1.05)
    ax.set_xlabel("Absolute matched-factor loading correlation to primary Factor1")
    ax.set_title("Factor1 is recovered under tissue-exclusion\nand preprocessing variants (absolute correlations)\n"
                 "(green=primary fit, orange=preprocessing variant, blue=leave-one-tissue-out;\n"
                 "flight-association P shown where independently tested)")
    add_panel_label(ax, "d")


def main():
    factor_scores, qc_matrix, regulators, loadings, flight_tests, robustness, loto, categories = load_data()
    factor1 = factor_scores["Factor1"]

    fig, axes = plt.subplots(2, 2, figsize=(16, 13))
    r_mat, p_mat, q_mat = panel_a_composition_heatmap(axes[0, 0], fig, factor1, qc_matrix, regulators)
    panel_b_top_loadings(axes[0, 1], loadings, categories)
    panel_c_per_mouse(axes[1, 0], factor_scores, flight_tests)
    panel_d_robustness(axes[1, 1], robustness, loto)

    fig.text(0.5, 0.005, "Factor 1's sign is arbitrary (MOFA+ factors are identified only up to sign): the direction of "
             "correlations in (a) and of higher/lower scores in (c) is not itself biologically meaningful.",
             ha="center", fontsize=8, style="italic")
    fig.tight_layout(rect=[0, 0.02, 1, 0.98])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out_path = FIG_DIR / f"fig3_factor1_structure.{ext}"
        fig.savefig(out_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print("Wrote", out_path)
    plt.close(fig)

    return {
        "panel_a_r": r_mat, "panel_a_p": p_mat, "panel_a_q": q_mat,
        "panel_b_top_loadings": loadings.assign(
            program=[idx.split("::", 1)[1].removeprefix("SEC::") for idx in loadings.index]
        )[["tissue", "program", "Factor1"]].reindex(
            loadings["Factor1"].abs().sort_values(ascending=False).index
        ).head(15),
        "panel_c_scores": factor_scores[["Factor1", "genotype", "flight"]],
        "panel_d_robustness": pd.DataFrame([
            {"variant": "Full six-tissue (primary)", "loading_corr_abs": 1.0, "flight_p": 0.0065},
            {"variant": "Unresidualized (raw)", "loading_corr_abs": abs(robustness.set_index(["variant_comparison", "target_factor_in_B"]).loc[("A_raw6_vs_B", "Factor1"), "loading_corr_to_B"]),
             "flight_p": robustness.set_index(["variant_comparison", "target_factor_in_B"]).loc[("A_raw6_vs_B", "Factor1"), "genotype_stratified_flight_permutation_p"]},
            {"variant": "4 QC-clean tissues", "loading_corr_abs": abs(robustness.set_index(["variant_comparison", "target_factor_in_B"]).loc[("C_clean4_vs_B", "Factor1"), "loading_corr_to_B"]),
             "flight_p": robustness.set_index(["variant_comparison", "target_factor_in_B"]).loc[("C_clean4_vs_B", "Factor1"), "genotype_stratified_flight_permutation_p"]},
        ] + [
            {"variant": f"Exclude {r['excluded_tissue']}", "loading_corr_abs": abs(r["loading_corr"]), "flight_p": np.nan}
            for _, r in loto[loto["target_factor"] == "Factor1"].iterrows()
        ]),
    }


if __name__ == "__main__":
    main()
