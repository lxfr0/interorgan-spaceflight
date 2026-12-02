"""Robustness check on the mTORC1-cholesterol "candidate bridge" finding
(Experiments 31/32): the Hallmark mTORC1
Signaling gene set shares 20 of its genes with the cholesterol program
gene sets (Hallmark Cholesterol Homeostasis + Reactome Cholesterol
Biosynthesis), which can generate correlation between the two scores by
construction rather than by a genuine regulatory relationship. This
script:

  1. Rebuilds the mTORC1 score with those 20 shared genes removed from
     the signature, and re-scores every tissue (same ssGSEA pipeline
     used throughout this project).
  2. Recomputes mTORC1-vs-Factor1 correlation with this cleaned score,
     per tissue.
  3. Computes flight/genotype-adjusted (partial) correlation, and
     within-flight-only / within-ground-only correlations separately,
     for the tissue where the original finding was reported (white
     adipose tissue) -- distinguishing "these two scores move together
     because flight moves both" from "these two scores track each
     other net of flight/genotype."
  4. Re-runs the nested regression (Factor1 ~ HIF1A + mTORC1_reduced +
     SREBF2) in white adipose tissue with the cleaned score.
  5. Bootstraps (1,000 resamples, mouse-level) confidence intervals for
     the raw correlation, the partial correlation, and the regression's
     delta R^2 from adding the reduced mTORC1 score.

Run directly:
    python src/discovery/state_experiment33_mtorc1_gene_overlap_robustness.py
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")
N_BOOT = 1000
SEED = 0


def fetch_mtorc1_genes() -> list[str]:
    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020",
        timeout=60,
    )
    resp.raise_for_status()
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] == "mTORC1 Signaling":
            return [g for g in fields[2:] if g]
    raise SystemExit("mTORC1 Signaling gene set not found")


def cholesterol_genes() -> set[str]:
    atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    genes = set()
    for program in ["HALLMARK::Cholesterol Homeostasis", "REACTOME::Cholesterol Biosynthesis R-HSA-191273"]:
        genes.update(g.upper() for g in atlas[program]["genes"])
    return genes


def build_reduced_gene_set() -> tuple[list[str], list[str]]:
    mtorc1 = [g.upper() for g in fetch_mtorc1_genes()]
    chol = cholesterol_genes()
    overlap = sorted(set(mtorc1) & chol)
    reduced = sorted(set(mtorc1) - chol)
    print(f"mTORC1 Signaling: {len(mtorc1)} genes; {len(overlap)} overlap with cholesterol "
          f"({len(chol)} genes); reduced set: {len(reduced)} genes")
    pd.DataFrame({"overlapping_gene_removed": overlap}).to_csv(
        OUT_DIR / "experiment33_removed_overlap_genes.csv", index=False
    )
    return reduced, overlap


def score_reduced_mtorc1(reduced_genes: list[str]) -> pd.DataFrame:
    import gseapy

    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)
    gene_sets = {"mTORC1_reduced": reduced_genes}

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
        z = (wide["mTORC1_reduced"] - wide["mTORC1_reduced"].mean()) / wide["mTORC1_reduced"].std(ddof=1)
        z.index = tissue_samples["mouse"].values
        for mouse, val in z.items():
            rows.append({"mouse": mouse, "tissue": tissue, "score_z": val})

    result = pd.DataFrame(rows)
    result.to_csv(OUT_DIR / "experiment33_mtorc1_reduced_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment33_mtorc1_reduced_scores.csv'}")
    return result


def load_labels() -> pd.DataFrame:
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)
    labels = sample_map.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]
    return labels


def per_tissue_correlation(mtorc1_reduced: pd.DataFrame, factor1: pd.Series) -> pd.DataFrame:
    rows = []
    for tissue in PRIMARY_TISSUES:
        sub = mtorc1_reduced[mtorc1_reduced["tissue"] == tissue].set_index("mouse")["score_z"]
        common = sub.index.intersection(factor1.index)
        r = sub.loc[common].corr(factor1.loc[common])
        rows.append({"tissue": tissue, "n_mice": len(common), "r_mTORC1_reduced_vs_Factor1": r})
    report = pd.DataFrame(rows).sort_values("r_mTORC1_reduced_vs_Factor1", key=abs, ascending=False)
    report.to_csv(OUT_DIR / "experiment33_mtorc1_reduced_vs_factor1.csv", index=False)
    print("\nReduced-signature mTORC1 vs. Factor1, per tissue:")
    print(report.to_string(index=False))
    return report


def residualize(y: pd.Series, labels: pd.DataFrame) -> pd.Series:
    common = y.index.intersection(labels.index)
    d = pd.concat([y.rename("y"), labels.loc[common]], axis=1).dropna()
    X = sm.add_constant(pd.get_dummies(d[["genotype", "flight"]], drop_first=True).astype(float))
    resid = sm.OLS(d["y"], X).fit().resid
    return resid


def stratified_and_partial_analysis(mtorc1_reduced: pd.DataFrame, factor1: pd.Series, labels: pd.DataFrame,
                                     tissue: str = "white adipose tissue") -> dict:
    sub = mtorc1_reduced[mtorc1_reduced["tissue"] == tissue].set_index("mouse")["score_z"]
    common = sub.index.intersection(factor1.index).intersection(labels.index)
    m, f = sub.loc[common], factor1.loc[common]
    lab = labels.loc[common]

    raw_r = m.corr(f)

    m_resid = residualize(m, labels)
    f_resid = residualize(f, labels)
    common_resid = m_resid.index.intersection(f_resid.index)
    partial_r = m_resid.loc[common_resid].corr(f_resid.loc[common_resid])

    flight_mask = lab["flight"].str.contains("Flight", case=False)
    ground_mask = lab["flight"].str.contains("Ground", case=False)
    r_flight_only = m.loc[flight_mask].corr(f.loc[flight_mask]) if flight_mask.sum() >= 4 else np.nan
    r_ground_only = m.loc[ground_mask].corr(f.loc[ground_mask]) if ground_mask.sum() >= 4 else np.nan

    result = {
        "tissue": tissue, "n_mice": len(common),
        "raw_correlation": raw_r,
        "flight_genotype_adjusted_partial_correlation": partial_r,
        "within_flight_only_correlation": r_flight_only,
        "n_flight_mice": int(flight_mask.sum()),
        "within_ground_only_correlation": r_ground_only,
        "n_ground_mice": int(ground_mask.sum()),
    }
    print(f"\n{tissue}: raw r={raw_r:.3f}, flight/genotype-adjusted partial r={partial_r:.3f}, "
          f"within-flight r={r_flight_only:.3f} (n={flight_mask.sum()}), "
          f"within-ground r={r_ground_only:.3f} (n={ground_mask.sum()})")
    pd.DataFrame([result]).to_csv(OUT_DIR / "experiment33_stratified_partial_correlations.csv", index=False)
    return result


def bootstrap_cis(mtorc1_reduced: pd.DataFrame, factor1: pd.Series, labels: pd.DataFrame,
                   regulators: pd.DataFrame, tissue: str = "white adipose tissue") -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    sub = mtorc1_reduced[mtorc1_reduced["tissue"] == tissue].set_index("mouse")["score_z"]
    hif1a = regulators[(regulators["regulator"] == "HIF1A") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]
    srebf2 = regulators[(regulators["regulator"] == "SREBF2") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]

    df = pd.concat([factor1.rename("Factor1"), hif1a.rename("HIF1A"), sub.rename("mTORC1_reduced"),
                     srebf2.rename("SREBF2")], axis=1).join(labels).dropna()
    mice = df.index.to_numpy()

    boot_raw_r, boot_partial_r, boot_delta_r2 = [], [], []
    for _ in range(N_BOOT):
        sample_idx = rng.choice(mice, size=len(mice), replace=True)
        d = df.loc[sample_idx].reset_index(drop=True)

        boot_raw_r.append(d["mTORC1_reduced"].corr(d["Factor1"]))

        X_labels = sm.add_constant(pd.get_dummies(d[["genotype", "flight"]], drop_first=True).astype(float))
        m_resid = sm.OLS(d["mTORC1_reduced"], X_labels).fit().resid
        f_resid = sm.OLS(d["Factor1"], X_labels).fit().resid
        boot_partial_r.append(np.corrcoef(m_resid, f_resid)[0, 1])

        X_full = sm.add_constant(d[["HIF1A", "mTORC1_reduced", "SREBF2"]])
        r2_full = sm.OLS(d["Factor1"], X_full).fit().rsquared
        X_reduced = sm.add_constant(d[["HIF1A", "SREBF2"]])
        r2_reduced = sm.OLS(d["Factor1"], X_reduced).fit().rsquared
        boot_delta_r2.append(r2_full - r2_reduced)

    def ci(vals):
        return np.nanpercentile(vals, [2.5, 97.5])

    result = pd.DataFrame([
        {"quantity": "raw_correlation", "point_estimate": df["mTORC1_reduced"].corr(df["Factor1"]),
         "ci_lo": ci(boot_raw_r)[0], "ci_hi": ci(boot_raw_r)[1]},
        {"quantity": "flight_genotype_adjusted_partial_correlation",
         "point_estimate": np.nanmedian(boot_partial_r),
         "ci_lo": ci(boot_partial_r)[0], "ci_hi": ci(boot_partial_r)[1]},
        {"quantity": "delta_R2_from_mTORC1_reduced",
         "point_estimate": np.nanmedian(boot_delta_r2),
         "ci_lo": ci(boot_delta_r2)[0], "ci_hi": ci(boot_delta_r2)[1]},
    ])
    result.to_csv(OUT_DIR / "experiment33_bootstrap_cis.csv", index=False)
    print(f"\nBootstrap 95% CIs ({tissue}, {N_BOOT} resamples):")
    print(result.to_string(index=False))
    return result


def nested_regression_reduced(mtorc1_reduced: pd.DataFrame, factor1: pd.Series, regulators: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for tissue in PRIMARY_TISSUES:
        hif1a = regulators[(regulators["regulator"] == "HIF1A") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]
        srebf2 = regulators[(regulators["regulator"] == "SREBF2") & (regulators["tissue"] == tissue)].set_index("mouse")["score_z"]
        mtor_t = mtorc1_reduced[mtorc1_reduced["tissue"] == tissue].set_index("mouse")["score_z"]

        df = pd.concat([factor1.rename("Factor1"), hif1a.rename("HIF1A"), mtor_t.rename("mTORC1_reduced"),
                         srebf2.rename("SREBF2")], axis=1).dropna()
        if len(df) < 10:
            continue

        X_full = sm.add_constant(df[["HIF1A", "mTORC1_reduced", "SREBF2"]])
        model_full = sm.OLS(df["Factor1"], X_full).fit()
        X_reduced = sm.add_constant(df[["HIF1A", "SREBF2"]])
        model_reduced = sm.OLS(df["Factor1"], X_reduced).fit()
        delta_r2 = model_full.rsquared - model_reduced.rsquared

        rows.append({
            "tissue": tissue, "n_mice": len(df),
            "delta_R2_from_mTORC1_reduced": delta_r2,
            "mTORC1_reduced_p": model_full.pvalues["mTORC1_reduced"],
        })

    report = pd.DataFrame(rows).sort_values("delta_R2_from_mTORC1_reduced", ascending=False)
    from statsmodels.stats.multitest import multipletests
    _, q, _, _ = multipletests(report["mTORC1_reduced_p"], method="fdr_bh")
    report["q_BH_across_6_tissues"] = q
    report.to_csv(OUT_DIR / "experiment33_nested_regression_reduced.csv", index=False)
    print("\nNested regression with reduced mTORC1 signature, per tissue:")
    print(report.to_string(index=False))
    return report


def main():
    reduced_genes, overlap = build_reduced_gene_set()
    mtorc1_reduced = score_reduced_mtorc1(reduced_genes)

    factor1 = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)["Factor1"]
    regulators = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    labels = load_labels()

    per_tissue_correlation(mtorc1_reduced, factor1)
    stratified_and_partial_analysis(mtorc1_reduced, factor1, labels)
    nested_regression_reduced(mtorc1_reduced, factor1, regulators)
    bootstrap_cis(mtorc1_reduced, factor1, labels, regulators)


if __name__ == "__main__":
    main()
