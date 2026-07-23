"""Assembles paper/source_data.xlsx: one sheet per main-text and
supplementary figure with the plotted numerical values and statistical
annotations underlying it (n, exact P/q, CI, effect size), per Nature
Communications' source-data requirement. Figures 1 and 4 are schematics
with no plotted data series (Fig. 4's numeric annotations are already
exact values quoted in its own text elements, not summarized data --
see Methods/Results for their source computations) and are not given
sheets here.

Run directly:
    python src/figures/build_source_data_workbook.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from figures.plot_fig3_corrected import main as build_fig3_data

STATE_DIR = Path("results/state_matrix")
GSE_DIR = Path("results/gse295428_replication")
SCRNA_DIR = Path("results/mouse_scrna")
HUMAN_DIR = Path("results/human_validation")
OUT_PATH = Path("paper/source_data.xlsx")


def sheet_fig2() -> pd.DataFrame:
    df = pd.read_csv(STATE_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)
    return df.reset_index().rename(columns={"index": "mouse"})[["mouse", "genotype", "flight", "Factor1", "Factor2"]]


def sheet_fig5() -> dict[str, pd.DataFrame]:
    return {
        "Fig5_per_celltype_mean": pd.read_csv(SCRNA_DIR / "factor_module_scores_by_celltype.csv"),
        "Fig5_per_mouse_scores": pd.read_csv(SCRNA_DIR / "factor_module_mouse_level_scores.csv"),
        "Fig5_mouse_level_test": pd.read_csv(SCRNA_DIR / "factor_module_mouse_level_permutation_test.csv"),
    }


def sheet_fig6bat() -> dict[str, pd.DataFrame]:
    return {
        "Fig6BAT_per_mouse_scores": pd.read_csv(GSE_DIR / "factor1_mouse_scores.csv"),
        "Fig6BAT_exact_test_stats": pd.read_csv(GSE_DIR / "primary_exact_test.csv"),
    }


def sheet_fig6expanded() -> pd.DataFrame:
    primary = pd.read_csv(GSE_DIR / "primary_exact_test.csv")
    expanded = pd.read_csv(GSE_DIR / "expanded_tissue_projection_results.csv")
    expanded = expanded[expanded["factor"] == "Factor1"]
    return pd.concat([primary, expanded], ignore_index=True)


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

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(OUT_PATH, engine="openpyxl") as writer:
        sheet_fig2().to_excel(writer, sheet_name="Fig2_two_axis_map", index=False)

        fig3_data["panel_a"].to_excel(writer, sheet_name="Fig3A_mTORC1_vs_Factor1", index=False)
        fig3_data["panel_a2_wat_mouse_level"].reset_index().rename(columns={"index": "mouse"}).to_excel(
            writer, sheet_name="Fig3A2_WAT_per_mouse", index=False)
        fig3_data["panel_b"].to_excel(writer, sheet_name="Fig3B_nested_regression", index=False)
        fig3_data["panel_c"].to_excel(writer, sheet_name="Fig3C_upstream_regulators", index=False)
        fig3_data["panel_d"].to_excel(writer, sheet_name="Fig3D_immune_axis", index=False)

        for name, df in sheet_fig5().items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_fig6bat().items():
            df.to_excel(writer, sheet_name=name, index=False)

        sheet_fig6expanded().to_excel(writer, sheet_name="Fig6_expanded_forest", index=False)

        for name, df in sheet_supp_fig_s1().items():
            df.to_excel(writer, sheet_name=name, index=False)

        for name, df in sheet_supp_fig_s2().items():
            df.to_excel(writer, sheet_name=name, index=False)

    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
