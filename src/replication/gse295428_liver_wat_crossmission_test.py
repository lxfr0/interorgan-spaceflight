"""LOCKED, EXPLORATORY -- cross-mission test of the OSD-457 hepatic-
hypoxia / WAT-NFKB1-RELA relationship (state_experiment40) in GSE295428
(RR-8), per config/gse295428_liver_wat_freeze_spec.json, frozen before
any GSE295428 Liver or WAT-depot score in this script was computed.

Predictor and outcome gene sets are read verbatim from experiment 40's
frozen definitions -- no gene-set refitting. SCAT is the declared
primary WAT depot (GSE295428 has no single generic WAT analogue; its
metadata splits white adipose into SCAT/GAT/MAT, each independently
complete), with GAT and MAT as a Holm-corrected secondary family.

Do NOT add this analysis, or any number from it, to any manuscript
file. See config/gse295428_liver_wat_freeze_spec.json's
manuscript_handling field.

Run directly:
    python src/replication/gse295428_liver_wat_crossmission_test.py
"""

__author__ = "Alexander Rahman"
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests

from common.freedman_lane import freedman_lane_exact_stratified, freedman_lane_exact_unrestricted
from replication.gse295428_replication import median_of_ratios_normalize, score_frozen_programs

OUT_DIR = Path("results/gse295428_replication")
BRIDGE_DIR = Path("results/state_matrix/bat_wat_bridge")
SECONDARY_ATLAS_PATH = Path("config/secondary_atlas.json")

PRIMARY_PB = OUT_DIR / "pseudobulk_gene_counts_geo_50pct_mt_primary.csv"
EXPANDED_PB = OUT_DIR / "expanded_tissue_pseudobulk_gene_counts_geo_50pct_mt_primary.csv"
SAMPLE_MANIFEST = OUT_DIR / "sample_manifest.csv"
PSEUDOBULK_QC = OUT_DIR / "pseudobulk_qc.csv"
EXPANDED_QC = OUT_DIR / "expanded_tissue_pseudobulk_qc.csv"

PRIMARY_DEPOT = "SCAT"
SECONDARY_DEPOTS = ["GAT", "MAT"]


def load_gene_lists() -> tuple[list[str], list[str]]:
    d = json.loads((BRIDGE_DIR / "experiment40_component_gene_lists.json").read_text())
    return d["metabolic_step1_final"]["Hypoxia"], d["wat_step2_final"]["NFKB1_RELA_targets"]


def load_tissue_counts(tissue: str) -> pd.DataFrame:
    primary = pd.read_csv(PRIMARY_PB, index_col=0)
    cols = [c for c in primary.columns if c.startswith(f"{tissue}_")]
    if not cols:
        expanded = pd.read_csv(EXPANDED_PB, index_col=0)
        cols = [c for c in expanded.columns if c.startswith(f"{tissue}_")]
        counts = expanded[cols].copy()
    else:
        counts = primary[cols].copy()
    counts.index = counts.index.str.upper()
    counts = counts.groupby(counts.index).sum()
    counts.columns = [c[len(tissue) + 1:] for c in counts.columns]  # "{treatment}_mouse{N}"
    return counts


def score_gene_set_ssgsea(counts: pd.DataFrame, gene_set: list[str], name: str) -> pd.Series:
    import gseapy

    expr = median_of_ratios_normalize(counts)
    res = gseapy.ssgsea(data=expr, gene_sets={name: sorted(set(g.upper() for g in gene_set))}, outdir=None,
                         sample_norm_method="rank", min_size=5, threads=4, no_plot=True)
    return res.res2d.pivot(index="Name", columns="Term", values="NES").apply(pd.to_numeric)[name]


def load_covariates(tissue: str, animal_ids: list[str]) -> pd.DataFrame:
    manifest = pd.read_csv(SAMPLE_MANIFEST)
    sub = manifest[manifest["tissue"] == tissue].drop_duplicates("animal_id").set_index("animal_id")
    return sub.loc[animal_ids, ["treatment", "age"]]


def load_technical_ncells(tissue: str) -> pd.Series:
    if tissue == "Liver":
        qc = pd.read_csv(PSEUDOBULK_QC)
        qc = qc[qc["tissue"] == "Liver"].set_index("animal_id")
        return qc["geo_50pct_mt_primary__n_final"]
    qc = pd.read_csv(EXPANDED_QC)
    qc = qc[qc["tissue"] == tissue].set_index("animal_id")
    return qc["n_cells_final"]


def build_paired_tech_pc1(liver_ncells: pd.Series, depot_ncells: pd.Series, common: list[str]) -> pd.Series:
    liver_log = np.log1p(liver_ncells.loc[common].astype(float))
    depot_log = np.log1p(depot_ncells.loc[common].astype(float))
    liver_z = (liver_log - liver_log.mean()) / liver_log.std(ddof=1)
    depot_z = (depot_log - depot_log.mean()) / depot_log.std(ddof=1)
    combined = pd.DataFrame({"liver": liver_z, "depot": depot_z}, index=common)
    pc1 = PCA(n_components=1).fit_transform(combined.values)[:, 0]
    return pd.Series(pc1, index=common)


def residualize(y: pd.Series, X_df: pd.DataFrame) -> np.ndarray:
    X = sm.add_constant(X_df, has_constant="add")
    return sm.OLS(y.values, X).fit().resid.values


def genuine_lomo(liver_score: pd.Series, depot_score: pd.Series, liver_ncells: pd.Series,
                  depot_ncells: pd.Series, common: list[str], liver_cov: pd.DataFrame) -> dict:
    """Real leave-one-animal-out: for each held-out animal, rebuilds the
    paired technical PC1 and refits both the x~Z and y~Z models on the
    remaining animals only, rather than dropping one entry from residuals
    that were computed once on the full sample (which still carries
    information from the held-out animal through the PCA/regression fit)."""
    rows = []
    for held_out in common:
        keep = [a for a in common if a != held_out]
        tech_pc1_k = build_paired_tech_pc1(liver_ncells, depot_ncells, keep)
        cov_k = pd.DataFrame({
            "is_spaceflight": (liver_cov.loc[keep, "treatment"] == "spaceflight").astype(float).values,
            "age": liver_cov.loc[keep, "age"].astype(float).values,
            "tech_pc1": tech_pc1_k.loc[keep].values,
        }, index=keep)
        x_resid_k = residualize(liver_score.loc[keep], cov_k)
        y_resid_k = residualize(depot_score.loc[keep], cov_k)
        rows.append({"held_out_animal": held_out, "r": float(np.corrcoef(x_resid_k, y_resid_k)[0, 1])})

    df = pd.DataFrame(rows)
    tech_pc1_full = build_paired_tech_pc1(liver_ncells, depot_ncells, common)
    cov_full = pd.DataFrame({
        "is_spaceflight": (liver_cov.loc[common, "treatment"] == "spaceflight").astype(float).values,
        "age": liver_cov.loc[common, "age"].astype(float).values,
        "tech_pc1": tech_pc1_full.loc[common].values,
    }, index=common)
    full_r = float(np.corrcoef(
        residualize(liver_score.loc[common], cov_full),
        residualize(depot_score.loc[common], cov_full),
    )[0, 1])
    return {
        "per_animal": df.to_dict(orient="records"),
        "r_range": [float(df["r"].min()), float(df["r"].max())],
        "fraction_same_sign_as_full": float(np.mean(np.sign(df["r"]) == np.sign(full_r))),
    }


def build_label_blind_pc1(counts: pd.DataFrame, secondary_atlas: dict) -> pd.Series:
    expr = median_of_ratios_normalize(counts)
    expr.index = expr.index.str.upper()
    # score_frozen_programs asserts ssGSEA returned every requested term (deliberately
    # strict elsewhere in this pipeline, where a silent drop would be a real bug). Here,
    # for a label-blind PC1 sensitivity check, some of the 36 secondary-atlas programs
    # can legitimately fail gseapy's own internal min_size filter in one small-tissue
    # pseudobulk matrix -- retry with whatever ssGSEA itself reports as missing, rather
    # than guess its filtering criterion in advance.
    program_names = list(secondary_atlas.keys())
    dropped_total = set()
    for _ in range(5):
        try:
            scores, _ = score_frozen_programs(expr, program_names, secondary_atlas)
            break
        except AssertionError as e:
            msg = str(e)
            if "missing:" not in msg:
                raise
            missing = {t.strip(" '\"") for t in msg.split("missing:")[1].strip(" {}\n").split(",")}
            program_names = [p for p in program_names if p not in missing]
            dropped_total |= missing
    else:
        raise RuntimeError("Could not stabilize the label-blind PC1 program set after 5 retries")
    if dropped_total:
        print(f"    (label-blind PC1: dropped {len(dropped_total)} program(s) ssGSEA could not score in this tissue: {dropped_total})")
    z = (scores - scores.mean()) / scores.std(ddof=1)
    z = z.dropna(axis=1, how="any")
    pc1 = PCA(n_components=1).fit_transform(z.values)[:, 0]
    return pd.Series(pc1, index=z.index)


def run_one_depot(depot: str, hypoxia_genes: list[str], nfkb_genes: list[str],
                   liver_counts: pd.DataFrame, liver_hypoxia_score: pd.Series,
                   liver_ncells: pd.Series, secondary_atlas: dict) -> dict:
    print(f"\n--- {depot} ---")
    depot_counts = load_tissue_counts(depot)
    depot_score = score_gene_set_ssgsea(depot_counts, nfkb_genes, "NFKB1_RELA_targets")
    depot_ncells = load_technical_ncells(depot)

    common = sorted(set(liver_hypoxia_score.index) & set(depot_score.index))
    print(f"Common animals (Liver & {depot}): {len(common)} -- {common}")

    liver_cov = load_covariates("Liver", common)
    tech_pc1 = build_paired_tech_pc1(liver_ncells, depot_ncells, common)

    cov_df = pd.DataFrame({
        "is_spaceflight": (liver_cov["treatment"] == "spaceflight").astype(float).values,
        "age": liver_cov["age"].astype(float).values,
        "tech_pc1": tech_pc1.loc[common].values,
    }, index=common)

    x_arr = liver_hypoxia_score.loc[common].values
    y_arr = depot_score.loc[common].values
    Z_arr = cov_df.values

    unrestricted = freedman_lane_exact_unrestricted(y_arr, x_arr, Z_arr)
    age_stratified = freedman_lane_exact_stratified(y_arr, x_arr, Z_arr, liver_cov["age"].values)
    lomo = genuine_lomo(liver_hypoxia_score, depot_score, liver_ncells, depot_ncells, common, liver_cov)

    print(f"  r={unrestricted['observed_r']:.4f}, GENUINE Freedman-Lane exact one-sided(neg) P={unrestricted['one_sided_p_negative']:.4f}, "
          f"two-sided P={unrestricted['two_sided_p']:.4f} ({unrestricted['n_total_exact_arrangements']} arrangements)")
    print(f"  age-stratified genuine Freedman-Lane one-sided(neg) P={age_stratified['one_sided_p_negative']:.4f}, "
          f"two-sided P={age_stratified['two_sided_p']:.4f} ({age_stratified['n_total_exact_arrangements']} arrangements)")
    print(f"  Genuine LOMO (tech PC1 + models refit per exclusion) r range {lomo['r_range']}, "
          f"{lomo['fraction_same_sign_as_full']*100:.1f}% same sign")

    print("  PC1-residualized sensitivity check...")
    # At n=7, the main model (intercept + is_spaceflight + age + tech_pc1 = 4 columns)
    # already leaves only 3 residual df. Adding both liver_pc1 and depot_pc1 on top
    # (6 columns total) leaves just 1 residual df, which forces ANY two residualized
    # variables to a mechanical, meaningless r=+-1.0 (first attempt at this check hit
    # exactly that degenerate case). Dropping age and tech_pc1 here specifically --
    # keeping is_spaceflight + liver_pc1 + depot_pc1 (4 columns, 3 residual df at n=7)
    # -- is a declared, small-n-driven compromise, not silently chosen.
    liver_pc1 = build_label_blind_pc1(liver_counts[[c for c in liver_counts.columns if c in common]], secondary_atlas)
    depot_pc1 = build_label_blind_pc1(depot_counts, secondary_atlas)
    common_pc1 = sorted(set(common) & set(liver_pc1.index) & set(depot_pc1.index))
    cov_pc1_df = pd.DataFrame({"is_spaceflight": cov_df.loc[common_pc1, "is_spaceflight"].values}, index=common_pc1)
    cov_pc1_df["liver_pc1"] = liver_pc1.loc[common_pc1].values
    cov_pc1_df["depot_pc1"] = depot_pc1.loc[common_pc1].values
    pc1_sensitivity = freedman_lane_exact_unrestricted(
        depot_score.loc[common_pc1].values, liver_hypoxia_score.loc[common_pc1].values, cov_pc1_df.values
    )
    print(f"  after residualizing on each tissue's own label-blind PC1 (n={len(common_pc1)}): "
          f"r={pc1_sensitivity['observed_r']:.4f}, one-sided(neg) P={pc1_sensitivity['one_sided_p_negative']:.4f}")

    return {
        "depot": depot, "n_animals": len(common), "common_animals": common,
        "unrestricted_exact_permutation": unrestricted,
        "age_stratified_exact_permutation": age_stratified,
        "leave_one_animal_out": lomo,
        "pc1_residualized_sensitivity": {**pc1_sensitivity, "n_animals": len(common_pc1)},
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hypoxia_genes, nfkb_genes = load_gene_lists()
    secondary_atlas = json.loads(SECONDARY_ATLAS_PATH.read_text())

    print("=== Scoring Liver Hypoxia (predictor, fixed across all depot comparisons) ===")
    liver_counts = load_tissue_counts("Liver")
    print(f"Liver usable animals: {liver_counts.shape[1]} -- {list(liver_counts.columns)}")
    liver_hypoxia_score = score_gene_set_ssgsea(liver_counts, hypoxia_genes, "Hypoxia")
    liver_ncells = load_technical_ncells("Liver")

    results = {}
    for depot in [PRIMARY_DEPOT] + SECONDARY_DEPOTS:
        results[depot] = run_one_depot(depot, hypoxia_genes, nfkb_genes, liver_counts, liver_hypoxia_score, liver_ncells, secondary_atlas)

    print("\n=== Holm correction across the 2 secondary depots (GAT, MAT) ===")
    secondary_p = [results[d]["unrestricted_exact_permutation"]["one_sided_p_negative"] for d in SECONDARY_DEPOTS]
    reject, adj_p, _, _ = multipletests(secondary_p, method="holm")
    for d, p in zip(SECONDARY_DEPOTS, adj_p):
        results[d]["holm_adjusted_secondary_p"] = float(p)
        print(f"  {d}: raw one-sided P={results[d]['unrestricted_exact_permutation']['one_sided_p_negative']:.4f} -> Holm-adjusted P={p:.4f}")

    primary_p = results[PRIMARY_DEPOT]["unrestricted_exact_permutation"]["one_sided_p_negative"]
    print(f"\nPrimary (SCAT, uncorrected -- single prespecified primary test): one-sided(neg) P={primary_p:.4f}")

    report = {
        "spec": "config/gse295428_liver_wat_freeze_spec.json",
        "predictor_gene_count": len(hypoxia_genes), "outcome_gene_count": len(nfkb_genes),
        "liver_n_animals": liver_counts.shape[1],
        "primary_depot": PRIMARY_DEPOT, "secondary_depots": SECONDARY_DEPOTS,
        "results_by_depot": results,
        "interpretation": (
            "A reproduced negative correlation here would support a genuine cross-mission signal, "
            "not causality, and not that 'Factor 1 drives Factor 2' -- it would mean the specific "
            "Liver-hypoxia/WAT-NFKB1-RELA pairing generalizes beyond OSD-457. A null result here means "
            "GSE295428 does not provide cross-mission support for this specific pairing; it does not "
            "invalidate the OSD-457 finding, which stands on its own robustness battery."
        ),
        "manuscript_handling": "NOT added to any manuscript file pending review.",
    }
    (OUT_DIR / "liver_wat_crossmission_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(f"\nWrote {OUT_DIR / 'liver_wat_crossmission_report.json'}")
    return report


if __name__ == "__main__":
    main()
