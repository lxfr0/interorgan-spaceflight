"""Exploratory analysis of the mTORC1 bridge finding (Experiment
31): four analyses to test whether mTORC1 is a genuine, non-redundant
regulatory node linking Factor1 (HIF1A/hypoxia) to the SREBF2/
cholesterol axis, or just a restatement of HIF1A itself.

  1. mTORC1 signaling vs. Factor1, systematically across all 6 tissues
     (formalizes what Experiment 31 already computed, reported here as
     its own analysis with a summary figure).
  2. Factor1 ~ HIF1A + mTORC1 + SREBF2 multiple regression per tissue,
     with a nested-model (drop-mTORC1) comparison to quantify mTORC1's
     *unique* variance contribution -- the direct test of "is mTORC1
     just another name for HIF1A."
  3. Upstream mTORC1 regulators: DDIT4/REDD1 (the direct hypoxia-
     inducible mTORC1 inhibitor), TSC2, RHEB (scored as their own
     normalized expression, since these are pathway components, not
     transcription factors with curated target lists) and an AKT/PI3K
     pathway proxy (ssGSEA, Hallmark "PI3K/AKT/mTOR Signaling") --
     tests whether the classical HIF1A -> DDIT4 -| TSC-RHEB -| mTORC1
     chain is visible in this data.
  4. mTORC1 vs. the immune axis: STAT1, NFkB (same tissue) and Factor2
     (MOFA) -- tests whether mTORC1 also touches the immune/interferon
     side, which would extend the "mTOR-centered adaptation" story
     beyond just Factor1/cholesterol.

Caution stated once, applies to all four: this is module-score
correlation, regression, and pathway-proxy analysis on bulk tissue
data -- no perturbation of mTORC1/AKT/AMPK exists in this dataset. The
supportable claim is "mTORC1 emerges as a candidate regulatory bridge,"
not "mTORC1 controls spaceflight adaptation."
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")
FIG_DIR = Path("figures")

UPSTREAM_GENES = ["Ddit4", "Tsc2", "Rheb"]  # mouse gene symbols; scored as own normalized expression
AKT_PATHWAY_PROXY = ("MSigDB_Hallmark_2020", "PI3K/AKT/mTOR  Signaling")


def load_merged_regulators() -> pd.DataFrame:
    return pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")


def load_mtorc1_scores() -> pd.DataFrame:
    df = pd.read_csv(OUT_DIR / "experiment31_pathway_proxy_scores.csv")
    return df[df["regulator"] == "mTORC1_signaling"]


def analysis1_mtorc1_vs_factor1() -> pd.DataFrame:
    mtorc1 = load_mtorc1_scores()
    factor1 = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)["Factor1"]

    rows = []
    for tissue in PRIMARY_TISSUES:
        sub = mtorc1[mtorc1["tissue"] == tissue].set_index("mouse")["score_z"]
        common = sub.index.intersection(factor1.index)
        r = sub.loc[common].corr(factor1.loc[common])
        rows.append({"tissue": tissue, "n_mice": len(common), "r_mTORC1_vs_Factor1": r})
    report = pd.DataFrame(rows).sort_values("r_mTORC1_vs_Factor1", key=abs, ascending=False)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment32_analysis1_mtorc1_vs_factor1.csv", index=False)
    print("Analysis 1: mTORC1 signaling vs. Factor1, per tissue:")
    print(report.to_string(index=False))
    return report


def analysis2_multiple_regression() -> pd.DataFrame:
    regulators = load_merged_regulators()
    mtorc1 = load_mtorc1_scores()
    factor1 = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)["Factor1"]

    rows = []
    for tissue in PRIMARY_TISSUES:
        hif1a = regulators[(regulators["regulator"] == "HIF1A") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]
        srebf2 = regulators[(regulators["regulator"] == "SREBF2") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]
        mtor_t = mtorc1[mtorc1["tissue"] == tissue].set_index("mouse")["score_z"]

        df = pd.concat([factor1.rename("Factor1"), hif1a.rename("HIF1A"), mtor_t.rename("mTORC1"), srebf2.rename("SREBF2")], axis=1).dropna()
        if len(df) < 10:
            continue

        X_full = sm.add_constant(df[["HIF1A", "mTORC1", "SREBF2"]])
        model_full = sm.OLS(df["Factor1"], X_full).fit()

        X_reduced = sm.add_constant(df[["HIF1A", "SREBF2"]])
        model_reduced = sm.OLS(df["Factor1"], X_reduced).fit()

        delta_r2 = model_full.rsquared - model_reduced.rsquared
        rows.append({
            "tissue": tissue, "n_mice": len(df),
            "R2_full_HIF1A_mTORC1_SREBF2": model_full.rsquared,
            "R2_reduced_HIF1A_SREBF2_only": model_reduced.rsquared,
            "delta_R2_from_mTORC1": delta_r2,
            "mTORC1_coef": model_full.params["mTORC1"], "mTORC1_p": model_full.pvalues["mTORC1"],
            "HIF1A_coef": model_full.params["HIF1A"], "HIF1A_p": model_full.pvalues["HIF1A"],
            "SREBF2_coef": model_full.params["SREBF2"], "SREBF2_p": model_full.pvalues["SREBF2"],
        })

    report = pd.DataFrame(rows).sort_values("delta_R2_from_mTORC1", ascending=False)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment32_analysis2_multiple_regression.csv", index=False)
    print("\nAnalysis 2: Factor1 ~ HIF1A + mTORC1 + SREBF2 (standardized), per tissue:")
    print(report.to_string(index=False))
    return report


def score_upstream_single_genes() -> pd.DataFrame:
    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)

    rows = []
    for tissue in PRIMARY_TISSUES:
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        counts = counts_all[sample_ids]
        vst_like = normalize_tissue(counts)
        expr_by_symbol = map_to_symbol(vst_like)

        for gene in UPSTREAM_GENES:
            candidates = [g for g in expr_by_symbol.index if g.lower() == gene.lower()]
            if not candidates:
                print(f"  ({gene} not found in {tissue} expression matrix)")
                continue
            expr = expr_by_symbol.loc[candidates[0], sample_ids]
            z = (expr - expr.mean()) / expr.std(ddof=1)
            for sid, val in zip(sample_ids, z.values):
                mouse = tissue_samples.set_index(tissue).loc[sid, "mouse"]
                rows.append({"mouse": mouse, "tissue": tissue, "regulator": gene, "score_z": val})

    result = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT_DIR / "experiment32_upstream_single_gene_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment32_upstream_single_gene_scores.csv'}")
    return result


def score_akt_pathway() -> pd.DataFrame:
    import gseapy
    import requests

    lib, term = AKT_PATHWAY_PROXY
    resp = requests.get(f"https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={lib}", timeout=60)
    resp.raise_for_status()
    genes = None
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] == term:
            genes = [g for g in fields[2:] if g]
            break
    if genes is None:
        raise SystemExit(f"Gene set '{term}' not found in {lib}")
    print(f"AKT_pathway ({term}): {len(genes)} genes")
    gene_sets = {"AKT_pathway": genes}

    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)

    rows = []
    for tissue in PRIMARY_TISSUES:
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        counts = counts_all[sample_ids]
        vst_like = normalize_tissue(counts)
        expr_by_symbol = map_to_symbol(vst_like)

        res = gseapy.ssgsea(
            data=expr_by_symbol, gene_sets=gene_sets, outdir=None,
            sample_norm_method="rank", min_size=5, threads=4, no_plot=True,
        )
        wide = res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)
        wide = wide.loc[sample_ids]
        wide.index = tissue_samples["mouse"].values
        z = (wide - wide.mean()) / wide.std(ddof=1)

        long = z.reset_index().melt(id_vars="index", var_name="regulator", value_name="score_z")
        long = long.rename(columns={"index": "mouse"})
        long["tissue"] = tissue
        rows.append(long)

    result = pd.concat(rows, ignore_index=True)
    result["regulator"] = "AKT_pathway"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT_DIR / "experiment32_akt_pathway_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment32_akt_pathway_scores.csv'}")
    return result


def analysis3_upstream_regulators() -> pd.DataFrame:
    single_genes = score_upstream_single_genes()
    akt = score_akt_pathway()
    upstream = pd.concat([single_genes, akt], ignore_index=True)

    mtorc1 = load_mtorc1_scores()
    hif1a = load_merged_regulators()
    hif1a = hif1a[hif1a["regulator"] == "HIF1A"]

    rows = []
    for candidate in upstream["regulator"].unique():
        cand = upstream[upstream["regulator"] == candidate]
        for tissue in cand["tissue"].unique():
            cand_t = cand[cand["tissue"] == tissue].set_index("mouse")["score_z"]

            mtor_t = mtorc1[mtorc1["tissue"] == tissue].set_index("mouse")["score_z"]
            common_m = cand_t.index.intersection(mtor_t.index)
            r_mtorc1 = cand_t.loc[common_m].corr(mtor_t.loc[common_m]) if len(common_m) >= 8 else np.nan

            hif1a_t = hif1a[hif1a["tissue"] == tissue].set_index("mouse")["score_z"]
            common_h = cand_t.index.intersection(hif1a_t.index)
            r_hif1a = cand_t.loc[common_h].corr(hif1a_t.loc[common_h]) if len(common_h) >= 8 else np.nan

            rows.append({"upstream_candidate": candidate, "tissue": tissue,
                         "r_vs_mTORC1": r_mtorc1, "r_vs_HIF1A": r_hif1a})

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment32_analysis3_upstream_regulators.csv", index=False)
    print("\nAnalysis 3: upstream mTORC1 regulators vs. mTORC1 and HIF1A, per tissue:")
    print(report.to_string(index=False))

    print("\nMean |r| per upstream candidate:")
    summary = report.assign(abs_r_mtorc1=report["r_vs_mTORC1"].abs(), abs_r_hif1a=report["r_vs_HIF1A"].abs())
    print(summary.groupby("upstream_candidate")[["abs_r_mtorc1", "abs_r_hif1a"]].mean().round(3))
    return report


def analysis4_immune_connection() -> pd.DataFrame:
    regulators = load_merged_regulators()
    mtorc1 = load_mtorc1_scores()
    factor2 = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)["Factor2"]

    rows = []
    for target in ["STAT1", "NFkB"]:
        target_df = regulators[regulators["regulator"] == target]
        for tissue in PRIMARY_TISSUES:
            target_t = target_df[target_df["tissue"] == tissue].set_index("mouse")["score_z"]
            mtor_t = mtorc1[mtorc1["tissue"] == tissue].set_index("mouse")["score_z"]
            common = target_t.index.intersection(mtor_t.index)
            r = target_t.loc[common].corr(mtor_t.loc[common]) if len(common) >= 8 else np.nan
            rows.append({"immune_marker": target, "tissue": tissue, "r_vs_mTORC1": r})

    for tissue in PRIMARY_TISSUES:
        mtor_t = mtorc1[mtorc1["tissue"] == tissue].set_index("mouse")["score_z"]
        common = mtor_t.index.intersection(factor2.index)
        r = mtor_t.loc[common].corr(factor2.loc[common])
        rows.append({"immune_marker": "Factor2_MOFA", "tissue": tissue, "r_vs_mTORC1": r})

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment32_analysis4_immune_connection.csv", index=False)
    print("\nAnalysis 4: mTORC1 vs. STAT1/NFkB/Factor2 (immune axis), per tissue:")
    print(report.to_string(index=False))
    return report


def plot_summary(a1: pd.DataFrame, a2: pd.DataFrame, a3: pd.DataFrame, a4: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(15, 11))

    ax = axes[0, 0]
    order = a1.sort_values("r_mTORC1_vs_Factor1")
    ax.barh(order["tissue"], order["r_mTORC1_vs_Factor1"], color="#166534")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("r (mTORC1 vs Factor1)")
    ax.set_title("Analysis 1: mTORC1 signaling tracks Factor1\n(strongest in adipose tissue + Liver)")

    ax = axes[0, 1]
    order2 = a2.sort_values("delta_R2_from_mTORC1")
    colors = ["#166534" if p < 0.05 else "#9ca3af" for p in order2["mTORC1_p"]]
    ax.barh(order2["tissue"], order2["delta_R2_from_mTORC1"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("delta R^2 from adding mTORC1 to HIF1A+SREBF2 model")
    ax.set_title("Analysis 2: mTORC1's unique contribution\n(green = mTORC1 coefficient p<0.05)")

    ax = axes[1, 0]
    pivot = a3.pivot_table(index="upstream_candidate", columns="tissue", values="r_vs_mTORC1")
    im = ax.imshow(pivot.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pivot.columns)), pivot.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pivot.index)), pivot.index)
    ax.set_title("Analysis 3: upstream candidates vs. mTORC1\n(DDIT4/TSC2/RHEB/AKT pathway, r per tissue)")
    fig.colorbar(im, ax=ax, label="r vs mTORC1", fraction=0.046)

    ax = axes[1, 1]
    pivot2 = a4.pivot_table(index="immune_marker", columns="tissue", values="r_vs_mTORC1")
    im2 = ax.imshow(pivot2.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(pivot2.columns)), pivot2.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(pivot2.index)), pivot2.index)
    ax.set_title("Analysis 4: mTORC1 vs. immune axis\n(STAT1/NFkB/Factor2, r per tissue)")
    fig.colorbar(im2, ax=ax, label="r vs mTORC1", fraction=0.046)

    fig.suptitle("mTORC1 mechanistic architecture: candidate bridge, not a proven controller (no perturbation data)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "mtorc1_mechanism_summary.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")


def run_mtorc1_mechanism_analysis():
    print("=== Analysis 1: mTORC1 vs Factor1, all tissues ===")
    a1 = analysis1_mtorc1_vs_factor1()

    print("\n=== Analysis 2: Factor1 ~ HIF1A + mTORC1 + SREBF2 ===")
    a2 = analysis2_multiple_regression()

    print("\n=== Analysis 3: upstream mTORC1 regulators ===")
    a3 = analysis3_upstream_regulators()

    print("\n=== Analysis 4: mTORC1 vs immune axis ===")
    a4 = analysis4_immune_connection()

    print("\n=== Summary figure ===")
    plot_summary(a1, a2, a3, a4)

    return a1, a2, a3, a4


if __name__ == "__main__":
    run_mtorc1_mechanism_analysis()
