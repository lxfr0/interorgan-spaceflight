"""Assembles paper/source_data.xlsx: one sheet per main-text and
supplementary figure with the plotted numerical values and statistical
annotations underlying it (n, exact P/q, CI, effect size), per Nature
Communications' source-data requirement. Figure 1 is a schematic with no
plotted data series and is not given a sheet here. The former Figure 4
(HIF1A/cholesterol/mTORC1 causal schematic) was retired from the
manuscript entirely (not moved to supplementary) since it was a
conceptual diagram, not a data figure. The former Figure 3
(mTORC1-bridge statistics, plot_fig3_corrected.py) moved to
Supplementary Fig. S3 -- its sheets are prefixed SuppS3 below. The new
main Figure 3 (Factor 1's biological composition and tissue robustness,
plot_fig3_factor1_structure.py) has no mTORC1 content.

Run directly:
    python src/figures/build_source_data_workbook.py
"""

__author__ = "Alexander Rahman"
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from figures.plot_fig3_corrected import main as build_supp_fig_s3_data
from figures.plot_fig3_factor1_structure import main as build_fig3_data

STATE_DIR = Path("results/state_matrix")
GSE_DIR = Path("results/gse295428_replication")
SCRNA_DIR = Path("results/mouse_scrna")
HUMAN_DIR = Path("results/human_validation")
OUT_PATH = Path("paper/source_data.xlsx")


def sheet_fig2() -> pd.DataFrame:
    df = pd.read_csv(STATE_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)
    return df.reset_index().rename(columns={"index": "mouse"})[["mouse", "genotype", "flight", "Factor1", "Factor2"]]


def sheet_fig4() -> dict[str, pd.DataFrame]:
    return {
        "Fig4_per_celltype_mean": pd.read_csv(SCRNA_DIR / "factor_module_scores_by_celltype.csv"),
        "Fig4_per_mouse_scores": pd.read_csv(SCRNA_DIR / "factor_module_mouse_level_scores.csv"),
        "Fig4_mouse_level_test": pd.read_csv(SCRNA_DIR / "factor_module_mouse_level_permutation_test.csv"),
    }


def sheet_fig5bat() -> dict[str, pd.DataFrame]:
    return {
        "Fig5BAT_per_mouse_scores": pd.read_csv(GSE_DIR / "factor1_mouse_scores.csv"),
        "Fig5BAT_exact_test_stats": pd.read_csv(GSE_DIR / "primary_exact_test.csv"),
    }


def sheet_fig6expanded() -> pd.DataFrame:
    expanded = pd.read_csv(GSE_DIR / "expanded_tissue_projection_results.csv")
    expanded = expanded[expanded["factor"] == "Factor1"].copy()
    expanded["q_bh_note"] = expanded.apply(
        lambda row: (
            "Not calculated: outside the nine-test BH family (incomplete n=7)"
            if pd.isna(row["q_bh_complete_family"])
            else "Included in the nine-test BH family"
        ),
        axis=1,
    )
    return expanded


def sheet_supp_fig_s3(supp_s3_data: dict) -> dict[str, pd.DataFrame]:
    return {
        "SuppS3A_mTORC1_vs_Factor1": supp_s3_data["panel_a"],
        "SuppS3A2_WAT_per_mouse": supp_s3_data["panel_a2_wat_mouse_level"].reset_index().rename(columns={"index": "mouse"}),
        "SuppS3B_nested_regression": supp_s3_data["panel_b"],
        "SuppS3C_upstream_regulators": supp_s3_data["panel_c"],
        "SuppS3D_immune_axis": supp_s3_data["panel_d"],
    }


def sheet_fig3_structure(fig3_data: dict) -> dict[str, pd.DataFrame]:
    return {
        "Fig3A_composition_r": fig3_data["panel_a_r"],
        "Fig3A_composition_p": fig3_data["panel_a_p"],
        "Fig3A_composition_q": fig3_data["panel_a_q"],
        "Fig3B_top_loadings": fig3_data["panel_b_top_loadings"],
        "Fig3C_per_mouse_scores": fig3_data["panel_c_scores"],
        "Fig3D_robustness": fig3_data["panel_d_robustness"],
    }


def sheet_supp_fig_s1() -> dict[str, pd.DataFrame]:
    return {
        "SuppS1_STAT1_by_celltype": pd.read_csv(HUMAN_DIR / "human1_stat_isgf3_by_celltype.csv"),
        "SuppS1_Factor1_proteomics": pd.read_csv(HUMAN_DIR / "human2_factor1_proteomics.csv"),
        "SuppS1_Factor1_metabolomics": pd.read_csv(HUMAN_DIR / "human2_factor1_metabolomics.csv"),
        "SuppS1_Alamar_summary": pd.read_csv(HUMAN_DIR / "human3_alamar_interferon_vegf_longitudinal.csv"),
        "SuppS1_Alamar_per_subject": pd.read_csv(HUMAN_DIR / "human3_alamar_per_subject.csv"),
    }


def sheet_supp_fig_s2() -> dict[str, pd.DataFrame]:
    return {
        "SuppS2_proteomics_GSEA": pd.read_csv(HUMAN_DIR / "human4_proteomics_gsea.csv"),
        "SuppS2_snRNA_permutation": pd.read_csv(HUMAN_DIR / "human4_snrna_permutation_enrichment.csv"),
        "SuppS2_Alamar_extended_summary": pd.read_csv(HUMAN_DIR / "human4_alamar_extended_factor1_markers.csv"),
        "SuppS2_Alamar_extended_per_subj": pd.read_csv(HUMAN_DIR / "human4_alamar_extended_per_subject.csv"),
        "SuppS2_metabolomics": pd.read_csv(HUMAN_DIR / "human4_metabolomics_glycolysis_cholesterol.csv"),
    }


def main():
    fig3_data = build_fig3_data()
    supp_s3_data = build_supp_fig_s3_data()

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(OUT_PATH, engine="openpyxl") as writer:
        sheet_fig2().to_excel(writer, sheet_name="Fig2_two_axis_map", index=False)

        for name, df in sheet_fig3_structure(fig3_data).items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_fig4().items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_fig5bat().items():
            df.to_excel(writer, sheet_name=name, index=False)

        sheet_fig6expanded().to_excel(writer, sheet_name="Fig6_expanded_forest", index=False)

        for name, df in sheet_supp_fig_s1().items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_supp_fig_s2().items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_supp_fig_s3(supp_s3_data).items():
            df.to_excel(writer, sheet_name=name, index=False)

    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
