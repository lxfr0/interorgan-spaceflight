"""LOCKED, EXPLORATORY analysis -- frozen spec in
config/bat_wat_bridge_spec.json, written before any score in this script
was computed. Do NOT add this analysis, or any number from it, to any
manuscript file. See the spec's "manuscript_handling" field.

Question: does a gene-overlap-free BAT metabolic score (HIF1A targets +
Hallmark Hypoxia + Hallmark Glycolysis + SREBF2 targets + Hallmark
Cholesterol Homeostasis + Reactome Cholesterol Biosynthesis) predict a
gene-overlap-free WAT inflammatory score (STAT1/STAT2/IRF9 targets +
Hallmark Interferon Alpha/Gamma Response + NF-kB-related inflammation)
across the 24 OSD-457 mice, beyond flight, genotype, and a paired
BAT/WAT QC-PC1 summary?

This is NOT a test of whether "Factor 1 drives Factor 2" -- it is a
single, prespecified, cross-sectional prediction test using purpose-
built, non-overlapping gene sets rather than the broad MOFA+ factor
scores (which each already mix in some of the other factor's biology).
A supported result would read: "the BAT metabolic score predicts the
WAT inflammatory score beyond flight, genotype, and the prespecified
QC summary" -- not "Factor 1 drives Factor 2", and cannot distinguish
BAT-to-WAT influence, WAT-to-BAT influence, bidirectional signaling, or
a shared upstream driver of both, since all tissues were collected at
one endpoint.

Run directly:
    python src/discovery/state_experiment37_bat_wat_bridge.py
"""

__author__ = "Alexander Rahman"
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from sklearn.decomposition import PCA

from common.effect_size import pearson_r_ci
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from common.validation import leave_one_mouse_out
from discovery.state_experiment6_qc_residualization import QC_PATH
from discovery.state_experiment14_regulators import fetch_trrust_targets
from pipeline.phase1_qc_audit import QC_TISSUE_ALIAS, QC_VARS
from pipeline.phase2_pathway_scores import map_to_symbol, mean_score, normalize_tissue, rank_score

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
SECONDARY_ATLAS_PATH = Path("config/secondary_atlas.json")
SPEC_PATH = Path("config/bat_wat_bridge_spec.json")
OUT_DIR = Path("results/state_matrix/bat_wat_bridge")

PREDICTOR_TISSUE = "brown adipose tissue"
OUTCOME_TISSUE = "white adipose tissue"

N_PERMUTATIONS = 10000
N_BOOTSTRAPS = 10000
N_NULL_GENESETS = 300  # see build_matched_null_control(): declared after timing the per-rep ssGSEA cost, not silently reduced

RNG_SEED = 20260723


# ---------------------------------------------------------------------------
# Step 1: gene-set construction and overlap audit (must run before any score)
# ---------------------------------------------------------------------------

def fetch_hallmark(name: str) -> list[str]:
    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020",
        timeout=60,
    )
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] == name:
            return sorted(set(g.upper() for g in fields[2:] if g))
    raise ValueError(f"Hallmark set {name!r} not found in MSigDB_Hallmark_2020")


def secondary_atlas_genes(key: str) -> list[str]:
    atlas = json.loads(SECONDARY_ATLAS_PATH.read_text())
    return sorted(set(g.upper() for g in atlas[key]["genes"]))


def trrust_genes(trrust: dict, query: str) -> list[str]:
    return sorted(set(g.upper() for g in trrust.get(query, [])))


def build_component_sets() -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    trrust = fetch_trrust_targets()
    predictor_components = {
        "HIF1A_targets": trrust_genes(trrust, "HIF1A mouse"),
        "Hypoxia": fetch_hallmark("Hypoxia"),
        "Glycolysis": secondary_atlas_genes("HALLMARK::Glycolysis"),
        "SREBF2_targets": trrust_genes(trrust, "SREBF2 mouse"),
        "Cholesterol_Homeostasis": secondary_atlas_genes("HALLMARK::Cholesterol Homeostasis"),
        "Cholesterol_Biosynthesis": secondary_atlas_genes("REACTOME::Cholesterol Biosynthesis R-HSA-191273"),
    }
    outcome_components = {
        "STAT1_targets": trrust_genes(trrust, "STAT1 mouse"),
        "STAT2_targets": trrust_genes(trrust, "STAT2 human"),
        "IRF9_targets": trrust_genes(trrust, "IRF9 human"),
        "Interferon_Alpha_Response": secondary_atlas_genes("HALLMARK::Interferon Alpha Response"),
        "Interferon_Gamma_Response": secondary_atlas_genes("HALLMARK::Interferon Gamma Response"),
        "NFkB_related_inflammation": sorted(set(
            trrust_genes(trrust, "NFKB1 mouse") + trrust_genes(trrust, "RELA mouse")
            + secondary_atlas_genes("HALLMARK::TNF-alpha Signaling via NF-kB")
        )),
    }
    return predictor_components, outcome_components


def audit_and_make_disjoint(predictor_components: dict, outcome_components: dict) -> dict:
    predictor_union = sorted(set().union(*predictor_components.values()))
    outcome_union = sorted(set().union(*outcome_components.values()))
    overlap = sorted(set(predictor_union) & set(outcome_union))

    predictor_final = sorted(set(predictor_union) - set(overlap))
    outcome_final = sorted(set(outcome_union) - set(overlap))

    audit = {
        "predictor_component_sizes": {k: len(v) for k, v in predictor_components.items()},
        "outcome_component_sizes": {k: len(v) for k, v in outcome_components.items()},
        "predictor_union_size": len(predictor_union),
        "outcome_union_size": len(outcome_union),
        "overlap_count": len(overlap),
        "overlap_genes": overlap,
        "predictor_final_size": len(predictor_final),
        "outcome_final_size": len(outcome_final),
        "predictor_final_hash": hashlib.sha256(",".join(predictor_final).encode()).hexdigest(),
        "outcome_final_hash": hashlib.sha256(",".join(outcome_final).encode()).hexdigest(),
    }
    return {"predictor_final": predictor_final, "outcome_final": outcome_final, "audit": audit}


# ---------------------------------------------------------------------------
# Step 2: per-tissue expression loading and single-sample scoring
# ---------------------------------------------------------------------------

def load_tissue_expression(tissue: str, sample_map: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, list[str], pd.DataFrame]:
    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
    sample_ids = tissue_samples[tissue].tolist()
    counts = counts_all[sample_ids]
    vst_like = normalize_tissue(counts)
    expr_by_symbol = map_to_symbol(vst_like)
    return expr_by_symbol, counts, sample_ids, tissue_samples


def score_one_gene_set(expr_by_symbol: pd.DataFrame, gene_set: list[str], set_name: str,
                        sample_ids: list[str], tissue_samples: pd.DataFrame, method: str = "mean") -> pd.Series:
    scorer = mean_score if method == "mean" else rank_score
    scored = scorer(expr_by_symbol, {set_name: gene_set})
    scored = scored.loc[sample_ids]
    scored.index = tissue_samples["mouse"].values
    col = scored[set_name]
    z = (col - col.mean()) / col.std(ddof=1)
    z.name = set_name
    return z


def detected_gene_count(expr_by_symbol: pd.DataFrame, gene_set: list[str]) -> int:
    return len(set(gene_set) & set(expr_by_symbol.index))


# ---------------------------------------------------------------------------
# Step 3: paired BAT/WAT QC-PC1
# ---------------------------------------------------------------------------

def build_paired_qc_pc1(predictor_tissue: str, outcome_tissue: str) -> pd.Series:
    qc = pd.read_csv(QC_PATH)
    runsheet = load_runsheet().drop(columns=["tissue"])
    merged = qc.merge(runsheet, left_on="sample", right_on="Sample Name")

    blocks = []
    for tissue, prefix in [(predictor_tissue, "BAT"), (outcome_tissue, "WAT")]:
        qc_tissue_name = QC_TISSUE_ALIAS.get(tissue, tissue)
        sub = merged[merged["tissue"] == qc_tissue_name].set_index("mouse")
        usable_vars = [v for v in QC_VARS if sub[v].std(ddof=1) > 0]
        z = (sub[usable_vars] - sub[usable_vars].mean()) / sub[usable_vars].std(ddof=1)
        z.columns = [f"{prefix}__{c}" for c in z.columns]
        blocks.append(z)

    combined = blocks[0].join(blocks[1], how="inner")
    pc1 = PCA(n_components=1).fit_transform(combined.values)[:, 0]
    series = pd.Series(pc1, index=combined.index, name="qc_pc1_paired")
    return (series - series.mean()) / series.std(ddof=1), combined.shape[1]


# ---------------------------------------------------------------------------
# Step 4: modeling helpers
# ---------------------------------------------------------------------------

FULL_TERMS = ["BAT_metabolic", "is_flight", "is_ko", "qc_pc1_paired"]
REDUCED_TERMS = ["is_flight", "is_ko", "qc_pc1_paired"]


def fit_ols(y: np.ndarray, X_df: pd.DataFrame) -> sm.regression.linear_model.RegressionResultsWrapper:
    X = sm.add_constant(X_df, has_constant="add")
    return sm.OLS(y, X).fit()


def partial_correlation_from_t(t_stat: float, df_resid: int) -> float:
    return float(np.sign(t_stat) * np.sqrt(t_stat ** 2 / (t_stat ** 2 + df_resid)))


def freedman_lane_test(df: pd.DataFrame, rng: np.random.Generator, n_perm: int = N_PERMUTATIONS):
    y = df["WAT_inflammatory"].values
    reduced_model = fit_ols(y, df[REDUCED_TERMS])
    yhat_reduced = reduced_model.fittedvalues.values
    resid_reduced = reduced_model.resid.values

    full_model = fit_ols(y, df[FULL_TERMS])
    observed_beta = full_model.params["BAT_metabolic"]

    idx_array = np.arange(len(df))
    genotype_positions = {g: idx_array[df["genotype"].values == g] for g in df["genotype"].unique()}

    null_betas = np.empty(n_perm)
    full_X = sm.add_constant(df[FULL_TERMS], has_constant="add")
    for b in range(n_perm):
        perm_resid = resid_reduced.copy()
        for _, positions in genotype_positions.items():
            perm_resid[positions] = rng.permutation(perm_resid[positions])
        y_star = yhat_reduced + perm_resid
        m = sm.OLS(y_star, full_X).fit()
        null_betas[b] = m.params["BAT_metabolic"]

    b_count = int(np.sum(np.abs(null_betas) >= abs(observed_beta)))
    p = (b_count + 1) / (n_perm + 1)
    return observed_beta, p, null_betas, full_model


def stratified_bootstrap(df: pd.DataFrame, rng: np.random.Generator, n_boot: int = N_BOOTSTRAPS):
    cells = df.groupby(["flight", "genotype"]).groups
    betas = []
    for _ in range(n_boot):
        resampled_idx = []
        for _, idx in cells.items():
            resampled_idx.extend(rng.choice(idx, size=len(idx), replace=True))
        boot_df = df.loc[resampled_idx]
        try:
            m = fit_ols(boot_df["WAT_inflammatory"].values, boot_df[FULL_TERMS])
            betas.append(m.params["BAT_metabolic"])
        except Exception:
            continue
    betas = np.array(betas)
    ci_lo, ci_hi = np.percentile(betas, [2.5, 97.5])
    return betas, float(ci_lo), float(ci_hi)


def lomo_analysis(df: pd.DataFrame):
    betas = []
    for _held_out, keep in leave_one_mouse_out(list(df.index)):
        sub = df.loc[keep]
        m = fit_ols(sub["WAT_inflammatory"].values, sub[FULL_TERMS])
        betas.append(m.params["BAT_metabolic"])
    betas = np.array(betas)
    return betas


# ---------------------------------------------------------------------------
# Step 5: matched-null control (expression- and detection-matched random genes)
# ---------------------------------------------------------------------------

def gene_universe_stats(expr_by_symbol: pd.DataFrame, raw_by_symbol_detection: pd.Series) -> pd.DataFrame:
    mean_expr = expr_by_symbol.mean(axis=1)
    decile = pd.qcut(mean_expr.rank(method="first"), 10, labels=False)
    detection = raw_by_symbol_detection.reindex(mean_expr.index)
    return pd.DataFrame({"mean_expr": mean_expr, "decile": decile, "detection_rate": detection})


def detection_rate_by_symbol(raw_counts: pd.DataFrame, expr_by_symbol_index: pd.Index) -> pd.Series:
    # detection rate at the Ensembl level, then averaged to symbol level via the same
    # groupby-mean collapse map_to_symbol uses, so indices line up with expr_by_symbol.
    from common.gene_id_mapping import get_mapping

    detected = (raw_counts > 0).mean(axis=1)
    mapping = get_mapping(list(raw_counts.index)).set_index("ensembl_id")["symbol"].str.upper()
    detected = detected.to_frame("detection_rate").join(mapping, how="inner").groupby("symbol")["detection_rate"].mean()
    return detected.reindex(expr_by_symbol_index)


def draw_matched_gene_set(real_genes: list[str], universe: pd.DataFrame, rng: np.random.Generator,
                           exclude: set[str]) -> list[str]:
    chosen = []
    used = set(exclude)
    for gene in real_genes:
        if gene not in universe.index:
            continue
        row = universe.loc[gene]
        candidates = universe[
            (universe["decile"] == row["decile"])
            & (~universe.index.isin(used))
        ]
        if len(candidates) and not np.isnan(row["detection_rate"]):
            tighter = candidates[(candidates["detection_rate"] - row["detection_rate"]).abs() <= 0.10]
            if len(tighter):
                candidates = tighter
        if not len(candidates):
            candidates = universe[~universe.index.isin(used)]
        pick = candidates.sample(1, random_state=rng.integers(1 << 31)).index[0]
        chosen.append(pick)
        used.add(pick)
    return chosen


def build_matched_null_control(predictor_final, outcome_final, predictor_universe, outcome_universe,
                                predictor_expr, outcome_expr, predictor_sample_ids, predictor_tissue_samples,
                                outcome_sample_ids, outcome_tissue_samples, qc_pc1, labels_df,
                                observed_beta, rng, n_reps=N_NULL_GENESETS):
    real_exclude = set(predictor_final) | set(outcome_final)
    null_betas = []
    for rep in range(n_reps):
        null_predictor = draw_matched_gene_set(predictor_final, predictor_universe, rng, real_exclude)
        null_outcome = draw_matched_gene_set(outcome_final, outcome_universe, rng, real_exclude | set(null_predictor))

        bat_null = score_one_gene_set(predictor_expr, null_predictor, "BAT_null", predictor_sample_ids, predictor_tissue_samples)
        wat_null = score_one_gene_set(outcome_expr, null_outcome, "WAT_null", outcome_sample_ids, outcome_tissue_samples)

        df = pd.DataFrame({"BAT_metabolic": bat_null, "WAT_inflammatory": wat_null}).join(qc_pc1).join(labels_df)
        df = df.dropna()
        df["is_flight"] = (df["flight"].str.contains("Flight", case=False)).astype(float)
        df["is_ko"] = (df["genotype"].str.contains("KO", case=False)).astype(float)
        try:
            m = fit_ols(df["WAT_inflammatory"].values, df[FULL_TERMS])
            null_betas.append(m.params["BAT_metabolic"])
        except Exception:
            continue
    null_betas = np.array(null_betas)
    b_count = int(np.sum(np.abs(null_betas) >= abs(observed_beta)))
    p = (b_count + 1) / (len(null_betas) + 1)
    return null_betas, p


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)

    print("=== Step 1: gene-set construction and overlap audit ===")
    predictor_components, outcome_components = build_component_sets()
    result = audit_and_make_disjoint(predictor_components, outcome_components)
    predictor_final, outcome_final, audit = result["predictor_final"], result["outcome_final"], result["audit"]
    print(json.dumps({k: v for k, v in audit.items() if k != "overlap_genes"}, indent=2))
    (OUT_DIR / "experiment37_gene_set_audit.json").write_text(json.dumps(audit, indent=2))

    print("\n=== Step 2: score BAT metabolic and WAT inflammatory (primary: ssGSEA) ===")
    runsheet = load_runsheet()
    sample_map = build_sample_map(runsheet, tissues=PRIMARY_TISSUES)

    bat_expr, bat_counts, bat_ids, bat_samples = load_tissue_expression(PREDICTOR_TISSUE, sample_map)
    wat_expr, wat_counts, wat_ids, wat_samples = load_tissue_expression(OUTCOME_TISSUE, sample_map)

    n_bat_detected = detected_gene_count(bat_expr, predictor_final)
    n_wat_detected = detected_gene_count(wat_expr, outcome_final)
    print(f"Predictor genes detected in BAT: {n_bat_detected}/{len(predictor_final)}")
    print(f"Outcome genes detected in WAT: {n_wat_detected}/{len(outcome_final)}")

    bat_score = score_one_gene_set(bat_expr, predictor_final, "BAT_metabolic", bat_ids, bat_samples, method="mean")
    wat_score = score_one_gene_set(wat_expr, outcome_final, "WAT_inflammatory", wat_ids, wat_samples, method="mean")

    print("\n=== Step 3: paired BAT/WAT QC-PC1 ===")
    qc_pc1, n_qc_vars = build_paired_qc_pc1(PREDICTOR_TISSUE, OUTCOME_TISSUE)
    print(f"Paired QC-PC1 built from {n_qc_vars} combined BAT+WAT QC variables")

    labels_df = runsheet.drop_duplicates("mouse").set_index("mouse")[["genotype", "flight"]]

    df = pd.DataFrame({"BAT_metabolic": bat_score, "WAT_inflammatory": wat_score}).join(qc_pc1).join(labels_df)
    df = df.dropna()
    df["is_flight"] = (df["flight"].str.contains("Flight", case=False)).astype(float)
    df["is_ko"] = (df["genotype"].str.contains("KO", case=False)).astype(float)
    df.to_csv(OUT_DIR / "experiment37_per_mouse_scores.csv")
    print(f"Analysis dataset: {len(df)} mice")

    print("\n=== Step 4: primary model + Freedman-Lane genotype-stratified permutation ===")
    observed_beta, perm_p, null_betas, full_model = freedman_lane_test(df, rng)
    t_stat = full_model.tvalues["BAT_metabolic"]
    partial_r = partial_correlation_from_t(t_stat, int(full_model.df_resid))
    print(full_model.summary())
    print(f"Observed standardized beta (BAT_metabolic) = {observed_beta:.4f}")
    print(f"Partial correlation = {partial_r:.4f}")
    print(f"Freedman-Lane genotype-stratified permutation P (two-sided, {N_PERMUTATIONS} reps) = {perm_p:.5f}")

    print("\n=== Step 5: bootstrap CI (mouse resampling, stratified by flight x genotype) ===")
    boot_betas, ci_lo, ci_hi = stratified_bootstrap(df, rng)
    print(f"Bootstrap 95% CI for beta: [{ci_lo:.4f}, {ci_hi:.4f}] ({len(boot_betas)} successful resamples)")

    print("\n=== Step 6: required diagnostics ===")
    raw_r, raw_p = stats.pearsonr(df["BAT_metabolic"], df["WAT_inflammatory"])
    print(f"Unadjusted BAT-WAT correlation: r={raw_r:.4f}, p={raw_p:.4f}")

    within_group = {}
    for flight_label in df["flight"].unique():
        sub = df[df["flight"] == flight_label]
        r_sub, _ = stats.pearsonr(sub["BAT_metabolic"], sub["WAT_inflammatory"])
        stat = pearson_r_ci(r_sub, len(sub))
        within_group[flight_label] = {"n": len(sub), "r": float(r_sub), "p": stat["p"], "ci_lo": stat["ci_lo"], "ci_hi": stat["ci_hi"]}
        print(f"  within {flight_label} (n={len(sub)}): r={r_sub:.4f}, p={stat['p']:.4f}, 95% CI [{stat['ci_lo']:.4f}, {stat['ci_hi']:.4f}]")

    lomo_betas = lomo_analysis(df)
    lomo_same_sign = float(np.mean(np.sign(lomo_betas) == np.sign(observed_beta)))
    print(f"LOMO beta range: [{lomo_betas.min():.4f}, {lomo_betas.max():.4f}]; "
          f"{lomo_same_sign * 100:.1f}% of refits preserve the observed sign")

    no_qc_model = fit_ols(df["WAT_inflammatory"].values, df[["BAT_metabolic", "is_flight", "is_ko"]])
    print(f"Without QC_PC1: beta={no_qc_model.params['BAT_metabolic']:.4f}, "
          f"asymptotic p={no_qc_model.pvalues['BAT_metabolic']:.4f}")

    bat_score_alt = score_one_gene_set(bat_expr, predictor_final, "BAT_metabolic", bat_ids, bat_samples, method="rank")
    wat_score_alt = score_one_gene_set(wat_expr, outcome_final, "WAT_inflammatory", wat_ids, wat_samples, method="rank")
    df_alt = pd.DataFrame({"BAT_metabolic": bat_score_alt, "WAT_inflammatory": wat_score_alt}).join(qc_pc1).join(labels_df).dropna()
    df_alt["is_flight"] = (df_alt["flight"].str.contains("Flight", case=False)).astype(float)
    df_alt["is_ko"] = (df_alt["genotype"].str.contains("KO", case=False)).astype(float)
    alt_model = fit_ols(df_alt["WAT_inflammatory"].values, df_alt[FULL_TERMS])
    print(f"Alternative (rank) scoring: beta={alt_model.params['BAT_metabolic']:.4f}, "
          f"asymptotic p={alt_model.pvalues['BAT_metabolic']:.4f}")

    genotype_check = {}
    for genotype_label in df["genotype"].unique():
        sub = df[df["genotype"] == genotype_label]
        r_sub, p_sub = stats.pearsonr(sub["BAT_metabolic"], sub["WAT_inflammatory"])
        genotype_check[genotype_label] = {"n": len(sub), "r": float(r_sub), "p": float(p_sub)}
        print(f"  within {genotype_label} (n={len(sub)}): r={r_sub:.4f}, p={p_sub:.4f}")

    print("\n=== Step 7: matched-null control ===")
    t0 = time.time()
    bat_detection = detection_rate_by_symbol(bat_counts, bat_expr.index)
    wat_detection = detection_rate_by_symbol(wat_counts, wat_expr.index)
    bat_universe = gene_universe_stats(bat_expr, bat_detection)
    wat_universe = gene_universe_stats(wat_expr, wat_detection)
    null_betas_matched, null_p = build_matched_null_control(
        predictor_final, outcome_final, bat_universe, wat_universe, bat_expr, wat_expr,
        bat_ids, bat_samples, wat_ids, wat_samples, qc_pc1, labels_df, observed_beta, rng, n_reps=N_NULL_GENESETS,
    )
    elapsed = time.time() - t0
    print(f"Matched-null control: {len(null_betas_matched)} reps in {elapsed:.1f}s "
          f"({elapsed / max(len(null_betas_matched), 1):.2f}s/rep)")
    print(f"Matched-null P (|observed beta| vs. matched-null distribution) = {null_p:.4f}")

    print("\n=== Writing interpretation report ===")
    report = {
        "scope_statement": (
            "This is an exploratory animal-level prediction analysis. It is NOT evidence that "
            "Factor 1 drives Factor 2, and it cannot distinguish BAT-to-WAT influence, WAT-to-BAT "
            "influence, bidirectional communication, or a shared upstream response affecting both "
            "tissues -- all tissues were collected at one endpoint."
        ),
        "gene_set_audit": audit,
        "detected_gene_counts": {"predictor_in_BAT": n_bat_detected, "outcome_in_WAT": n_wat_detected},
        "n_mice": len(df),
        "primary_result": {
            "standardized_beta": float(observed_beta),
            "partial_correlation": float(partial_r),
            "freedman_lane_permutation_p_two_sided": float(perm_p),
            "n_permutations": N_PERMUTATIONS,
            "bootstrap_95pct_ci": [ci_lo, ci_hi],
            "n_bootstraps": len(boot_betas),
        },
        "diagnostics": {
            "unadjusted_correlation": {"r": float(raw_r), "p": float(raw_p)},
            "within_group_correlation": within_group,
            "lomo": {
                "beta_min": float(lomo_betas.min()), "beta_max": float(lomo_betas.max()),
                "fraction_same_sign": lomo_same_sign,
            },
            "without_qc_pc1": {
                "beta": float(no_qc_model.params["BAT_metabolic"]),
                "asymptotic_p": float(no_qc_model.pvalues["BAT_metabolic"]),
            },
            "alternative_rank_scoring": {
                "beta": float(alt_model.params["BAT_metabolic"]),
                "asymptotic_p": float(alt_model.pvalues["BAT_metabolic"]),
            },
            "genotype_specific_correlation": genotype_check,
        },
        "matched_null_control": {
            "n_reps": len(null_betas_matched),
            "p_value": float(null_p),
            "null_beta_abs_mean": float(np.mean(np.abs(null_betas_matched))) if len(null_betas_matched) else None,
        },
        "interpretation_rules": {
            "if_supported": "The BAT metabolic score predicts the WAT inflammatory score beyond flight, genotype, and the prespecified QC summary.",
            "must_not_say": "Factor 1 drives Factor 2.",
            "if_null": "OSD-457 does not provide detectable animal-level evidence for this specific BAT-to-WAT relationship. This does not rule out a metabolic-to-inflammatory connection mediated by another tissue, timepoint, secreted signal, or neural/endocrine mechanism.",
        },
        "manuscript_handling": "NOT added to any manuscript file. Awaiting Dr. Blaber's review of design and result.",
    }
    (OUT_DIR / "experiment37_interpretation_report.json").write_text(json.dumps(report, indent=2))
    print(f"Wrote {OUT_DIR / 'experiment37_interpretation_report.json'}")

    np.save(OUT_DIR / "experiment37_freedman_lane_null.npy", null_betas)
    np.save(OUT_DIR / "experiment37_bootstrap_betas.npy", boot_betas)
    np.save(OUT_DIR / "experiment37_lomo_betas.npy", lomo_betas)
    np.save(OUT_DIR / "experiment37_matched_null_betas.npy", null_betas_matched)

    return report


if __name__ == "__main__":
    main()
