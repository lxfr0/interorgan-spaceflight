"""HIF1A x cholesterol reframing round -- Experiment 30 found HIF1A
co-varies with the cholesterol/lipid composite (SPC1) but shares zero
TRRUST target genes with the cholesterol gene sets, and that the true
same-tissue Liver cholesterol driver is SREBF2, not HIF1A. The revised
biological model is two coordinated-but-distinct programs (HIF1A/
hypoxia-stress vs. SREBF2/lipid) rather than one driving the other
directly. This experiment asks the resulting next question: what, if
anything, sits on a plausible path between them?

Four literature-motivated candidates, all classically placed between
oxygen/energy sensing and lipid metabolism:
  - PPARA: already in the regulator panel (Experiment 16), fatty-acid
    oxidation/mitochondrial metabolism.
  - FOXO: already in the regulator panel, stress/metabolic adaptation.
  - AMPK signaling: not a single TF, so no TRRUST target list exists;
    scored instead via ssGSEA on Reactome's "Energy Dependent
    Regulation of mTOR by LKB1-AMPK" gene set (the literal AMPK-mTOR
    energy-sensing pathway) -- a declared substitute for a TRRUST-style
    target-gene score, same as the Hallmark Hypoxia proxy used
    elsewhere in this project for non-TF programs.
  - mTORC1 signaling: same reasoning, scored via the official MSigDB
    Hallmark "mTORC1 Signaling" set.

Three tests, in order of strength of claim:
  1. Score-level: does the candidate correlate with *both* the HIF1A
     side (HIF1A regulator score, same tissue) and the cholesterol side
     (SPC1 composite; SREBF2 in Liver)? A candidate that only tracks one
     side is not a bridge.
  2. Partial correlation: in the tissues where HIF1A's correlation with
     the cholesterol composite (SPC1) is strongest (Spleen, brown/white
     adipose -- Experiment 30), does controlling for the candidate
     shrink the HIF1A-SPC1 correlation? A real mediator should shrink
     it; an independent third program should not.
  3. Gene-level: for the best-ranked candidate, if it is a TF (PPARA,
     FOXO), does its TRRUST target list overlap the cholesterol gene
     sets any better than HIF1A's did (which was zero)?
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
import requests

from pipeline.phase2_pathway_scores import map_to_symbol, normalize_tissue
from common.sample_map import PRIMARY_TISSUES, build_sample_map, load_runsheet
from discovery.state_experiment14_regulators import fetch_trrust_targets

COUNTS_PATH = "data/raw/OSD-457/counts_all_tissues.csv"
OUT_DIR = Path("results/state_matrix")

PATHWAY_PROXIES = {
    "AMPK_signaling": ("Reactome_2022", "Energy Dependent Regulation Of mTOR By LKB1-AMPK R-HSA-380972"),
    "mTORC1_signaling": ("MSigDB_Hallmark_2020", "mTORC1 Signaling"),
}
TF_CANDIDATES = ["PPARA", "FOXO"]
ALL_CANDIDATES = TF_CANDIDATES + list(PATHWAY_PROXIES)

# tissues where HIF1A's correlation with the SPC1 cholesterol composite
# was strongest in Experiment 30 (all |r| > 0.5, all negative sign)
BRIDGE_TEST_TISSUES = ["Spleen", "white adipose tissue", "brown adipose tissue"]


def fetch_library(library: str) -> dict[str, list[str]]:
    resp = requests.get(
        f"https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={library}", timeout=60
    )
    resp.raise_for_status()
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        sets[fields[0]] = [g for g in fields[2:] if g]
    return sets


def score_pathway_proxies_per_tissue() -> pd.DataFrame:
    import gseapy

    lib_cache = {lib for lib, _ in PATHWAY_PROXIES.values()}
    libraries = {lib: fetch_library(lib) for lib in lib_cache}
    gene_sets = {name: libraries[lib][term] for name, (lib, term) in PATHWAY_PROXIES.items()}
    for name, genes in gene_sets.items():
        print(f"{name}: {len(genes)} genes")

    counts_all = pd.read_csv(COUNTS_PATH, index_col=0)
    df = load_runsheet()
    sample_map = build_sample_map(df, tissues=PRIMARY_TISSUES)

    rows = []
    for tissue in PRIMARY_TISSUES:
        tissue_samples = sample_map[["mouse", "genotype", "flight", tissue]].dropna(subset=[tissue])
        sample_ids = tissue_samples[tissue].tolist()
        print(f"Scoring AMPK/mTORC1 proxies in {tissue} ({len(sample_ids)} mice)...")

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
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT_DIR / "experiment31_pathway_proxy_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'experiment31_pathway_proxy_scores.csv'}")
    return result


def load_all_candidate_scores() -> pd.DataFrame:
    old = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    old = old[old["regulator"].isin(TF_CANDIDATES)]
    proxies = pd.read_csv(OUT_DIR / "experiment31_pathway_proxy_scores.csv")
    return pd.concat([old, proxies], ignore_index=True)


def bridge_correlation_test(candidates: pd.DataFrame) -> pd.DataFrame:
    hif1a = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    hif1a = hif1a[hif1a["regulator"] == "HIF1A"].set_index(["tissue", "mouse"])["score_z"]

    srebf2_liver = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    srebf2_liver = srebf2_liver[(srebf2_liver["regulator"] == "SREBF2") & (srebf2_liver["tissue"] == "Liver")].set_index("mouse")["score_z"]

    sparsepca = pd.read_csv(OUT_DIR / "experiment11_sparsepca_scores.csv", index_col=0)["SPC1"]

    factor_scores = pd.read_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv", index_col=0)["Factor1"]

    rows = []
    for candidate in ALL_CANDIDATES:
        cand = candidates[candidates["regulator"] == candidate]
        for tissue in cand["tissue"].unique():
            cand_t = cand[cand["tissue"] == tissue].set_index("mouse")["score_z"]

            # vs. HIF1A, same tissue
            if tissue in hif1a.index.get_level_values("tissue"):
                hif1a_t = hif1a.xs(tissue, level="tissue")
                common = cand_t.index.intersection(hif1a_t.index)
                r_hif1a = cand_t.loc[common].corr(hif1a_t.loc[common])
            else:
                r_hif1a = np.nan

            # vs. Factor1 (MOFA whole-organism HIF1A axis)
            common_f1 = cand_t.index.intersection(factor_scores.index)
            r_factor1 = cand_t.loc[common_f1].corr(factor_scores.loc[common_f1])

            # vs. cholesterol composite (SPC1)
            common_spc = cand_t.index.intersection(sparsepca.index)
            r_spc1 = cand_t.loc[common_spc].corr(sparsepca.loc[common_spc])

            # vs. SREBF2 in Liver (cross-tissue correlation, candidate's own tissue vs Liver SREBF2)
            common_srebf2 = cand_t.index.intersection(srebf2_liver.index)
            r_srebf2 = cand_t.loc[common_srebf2].corr(srebf2_liver.loc[common_srebf2])

            rows.append({
                "candidate": candidate, "tissue": tissue,
                "r_vs_HIF1A_same_tissue": r_hif1a, "r_vs_Factor1": r_factor1,
                "r_vs_SPC1_cholesterol": r_spc1, "r_vs_SREBF2_Liver": r_srebf2,
            })

    report = pd.DataFrame(rows)
    report["bridge_score"] = (report["r_vs_HIF1A_same_tissue"].abs().fillna(0) *
                               report[["r_vs_SPC1_cholesterol", "r_vs_SREBF2_Liver"]].abs().max(axis=1))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment31_bridge_correlations.csv", index=False)

    print("\nCandidate bridge scores (|r vs HIF1A| x max(|r vs SPC1|, |r vs SREBF2-Liver|)), top 15:")
    print(report.sort_values("bridge_score", ascending=False).head(15).to_string(index=False))

    print("\nMean bridge score per candidate (across tissues):")
    print(report.groupby("candidate")["bridge_score"].mean().sort_values(ascending=False).round(3))
    return report


def partial_correlation(x: pd.Series, y: pd.Series, z: pd.Series) -> float:
    """Partial correlation of x,y controlling for z, via residualization."""
    df = pd.concat([x.rename("x"), y.rename("y"), z.rename("z")], axis=1).dropna()
    rx = df["x"] - np.polyval(np.polyfit(df["z"], df["x"], 1), df["z"])
    ry = df["y"] - np.polyval(np.polyfit(df["z"], df["y"], 1), df["z"])
    return rx.corr(ry)


def mediation_test(candidates: pd.DataFrame) -> pd.DataFrame:
    hif1a = pd.read_csv(OUT_DIR / "experiment16_expanded_regulator_scores.csv")
    hif1a = hif1a[hif1a["regulator"] == "HIF1A"]
    sparsepca = pd.read_csv(OUT_DIR / "experiment11_sparsepca_scores.csv", index_col=0)["SPC1"]

    rows = []
    for tissue in BRIDGE_TEST_TISSUES:
        hif1a_t = hif1a[hif1a["tissue"] == tissue].set_index("mouse")["score_z"]
        common0 = hif1a_t.index.intersection(sparsepca.index)
        raw_r = hif1a_t.loc[common0].corr(sparsepca.loc[common0])

        for candidate in ALL_CANDIDATES:
            cand_t = candidates[(candidates["regulator"] == candidate) & (candidates["tissue"] == tissue)]
            if cand_t.empty:
                continue
            cand_s = cand_t.set_index("mouse")["score_z"]
            common = hif1a_t.index.intersection(sparsepca.index).intersection(cand_s.index)
            if len(common) < 8:
                continue
            partial_r = partial_correlation(hif1a_t.loc[common], sparsepca.loc[common], cand_s.loc[common])
            rows.append({
                "tissue": tissue, "candidate": candidate,
                "raw_HIF1A_vs_SPC1_r": hif1a_t.loc[common].corr(sparsepca.loc[common]),
                "partial_r_controlling_for_candidate": partial_r,
            })

    report = pd.DataFrame(rows)
    report["pct_shrinkage"] = 100 * (1 - report["partial_r_controlling_for_candidate"].abs() / report["raw_HIF1A_vs_SPC1_r"].abs())
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment31_mediation_test.csv", index=False)

    print(f"\nMediation test: does controlling for each candidate shrink HIF1A-vs-SPC1 correlation in {BRIDGE_TEST_TISSUES}?")
    print(report.to_string(index=False))
    return report


def gene_overlap_for_candidate(candidate: str) -> dict:
    if candidate not in TF_CANDIDATES:
        print(f"\n({candidate} is a pathway proxy, not a single TF -- no TRRUST target list to check)")
        return {}

    trrust = fetch_trrust_targets()
    tf_key_map = {"PPARA": ["PPARA mouse"], "FOXO": ["FOXO1 mouse", "FOXO3 mouse"]}
    targets = set()
    for tf in tf_key_map[candidate]:
        targets.update(g.upper() for g in trrust.get(tf, []))

    import json
    atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    cholesterol_genes = set()
    for program in ["HALLMARK::Cholesterol Homeostasis", "REACTOME::Cholesterol Biosynthesis R-HSA-191273"]:
        cholesterol_genes.update(g.upper() for g in atlas[program]["genes"])

    overlap = sorted(targets & cholesterol_genes)
    print(f"\n{candidate} TRRUST targets ({len(targets)}) x Cholesterol genes ({len(cholesterol_genes)}): "
          f"{len(overlap)} genes -- {overlap or 'none'}")
    return {"candidate": candidate, "n_targets": len(targets), "n_cholesterol_genes": len(cholesterol_genes),
            "overlap": overlap}


def pathway_proxy_gene_overlap() -> pd.DataFrame:
    """For the two non-TF pathway proxies (AMPK, mTORC1), there is no
    TRRUST target list to check -- but they ARE themselves gene sets, so
    check their direct gene-level overlap with HIF1A's TRRUST targets and
    with the cholesterol gene sets. This is the more relevant gene-level
    question for a pathway signature than the TF-target check used for
    PPARA/FOXO."""
    import json

    trrust = fetch_trrust_targets()
    hif1a_targets = set(g.upper() for g in trrust.get("HIF1A mouse", []))

    atlas = json.loads(Path("config/secondary_atlas.json").read_text())
    cholesterol_genes = set()
    for program in ["HALLMARK::Cholesterol Homeostasis", "REACTOME::Cholesterol Biosynthesis R-HSA-191273"]:
        cholesterol_genes.update(g.upper() for g in atlas[program]["genes"])

    lib_cache: dict[str, dict[str, list[str]]] = {}
    rows = []
    for name, (lib, term) in PATHWAY_PROXIES.items():
        if lib not in lib_cache:
            lib_cache[lib] = fetch_library(lib)
        genes = set(g.upper() for g in lib_cache[lib][term])
        hif1a_overlap = sorted(genes & hif1a_targets)
        chol_overlap = sorted(genes & cholesterol_genes)
        print(f"\n{name} ({len(genes)} genes):")
        print(f"  x HIF1A targets ({len(hif1a_targets)}): {len(hif1a_overlap)} -- {hif1a_overlap or 'none'}")
        print(f"  x Cholesterol genes ({len(cholesterol_genes)}): {len(chol_overlap)} -- {chol_overlap or 'none'}")
        rows.append({
            "pathway_proxy": name, "n_genes": len(genes),
            "n_hif1a_overlap": len(hif1a_overlap), "hif1a_overlap_genes": "; ".join(hif1a_overlap),
            "n_cholesterol_overlap": len(chol_overlap), "cholesterol_overlap_genes": "; ".join(chol_overlap),
        })

    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "experiment31_pathway_proxy_gene_overlap.csv", index=False)
    return report


def plot_bridge_network(mediation_report: pd.DataFrame, pathway_overlap_report: pd.DataFrame) -> None:
    mtor_wat = mediation_report[(mediation_report["candidate"] == "mTORC1_signaling") & (mediation_report["tissue"] == "white adipose tissue")].iloc[0]
    mtor_bat = mediation_report[(mediation_report["candidate"] == "mTORC1_signaling") & (mediation_report["tissue"] == "brown adipose tissue")].iloc[0]
    ampk_bat = mediation_report[(mediation_report["candidate"] == "AMPK_signaling") & (mediation_report["tissue"] == "brown adipose tissue")].iloc[0]
    ppara_shrinkage = mediation_report[mediation_report["candidate"] == "PPARA"]["pct_shrinkage"]

    mtor_overlap_n = pathway_overlap_report[pathway_overlap_report["pathway_proxy"] == "mTORC1_signaling"]["n_cholesterol_overlap"].iloc[0]
    ampk_overlap_n = pathway_overlap_report[pathway_overlap_report["pathway_proxy"] == "AMPK_signaling"]["n_cholesterol_overlap"].iloc[0]

    fig, ax = plt.subplots(figsize=(12, 11))
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.text(0.5, 0.97, "Spaceflight adaptation: coordinated HIF1A and cholesterol programs, linked via mTORC1",
            ha="center", fontsize=12.5, fontweight="bold")

    top_box = (0.32, 0.84, 0.36, 0.09)
    ax.add_patch(plt.Rectangle(top_box[:2], top_box[2], top_box[3], facecolor="#f3f4f6", edgecolor="#374151", linewidth=1.5))
    ax.text(top_box[0] + top_box[2] / 2, top_box[1] + top_box[3] / 2, "Whole-organism adaptation state\n(Factor1, MOFA+)",
            ha="center", va="center", fontsize=10, fontweight="bold")

    hif1a_box = (0.05, 0.60, 0.24, 0.11)
    chol_box = (0.71, 0.60, 0.24, 0.11)
    for box, label, color in [
        (hif1a_box, "HIF1A axis\n(hypoxia / stress)", "#eef2ff"),
        (chol_box, "SREBF2 / Cholesterol axis\n(Liver r=0.86-0.92)", "#fef3c7"),
    ]:
        ax.add_patch(plt.Rectangle(box[:2], box[2], box[3], facecolor=color, edgecolor="#374151", linewidth=1.5))
        ax.text(box[0] + box[2] / 2, box[1] + box[3] / 2, label, ha="center", va="center", fontsize=10, fontweight="bold")

    ax.annotate("", xy=(hif1a_box[0] + hif1a_box[2] * 0.7, hif1a_box[1] + hif1a_box[3]), xytext=(0.42, top_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#374151"))
    ax.annotate("", xy=(chol_box[0] + chol_box[2] * 0.3, chol_box[1] + chol_box[3]), xytext=(0.58, top_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#374151"))

    mtor_box = (0.36, 0.38, 0.28, 0.11)
    ax.add_patch(plt.Rectangle(mtor_box[:2], mtor_box[2], mtor_box[3], facecolor="#dcfce7", edgecolor="#166534", linewidth=2))
    ax.text(mtor_box[0] + mtor_box[2] / 2, mtor_box[1] + mtor_box[3] / 2, "mTORC1 signaling\n(primary bridge candidate)",
            ha="center", va="center", fontsize=10.5, fontweight="bold")

    ax.annotate("", xy=(mtor_box[0] + mtor_box[2] * 0.35, mtor_box[1] + mtor_box[3]), xytext=(hif1a_box[0] + hif1a_box[2] * 0.8, hif1a_box[1]),
                arrowprops=dict(arrowstyle="->", lw=1.5, color="#166534"))
    ax.text(0.24, 0.53, f"r=-0.58 (WAT), -0.50 (BAT)\n(mTORC1 down when HIF1A up)", ha="center", fontsize=8)

    ax.annotate("", xy=(chol_box[0] + chol_box[2] * 0.2, chol_box[1]), xytext=(mtor_box[0] + mtor_box[2] * 0.65, mtor_box[1] + mtor_box[3]),
                arrowprops=dict(arrowstyle="->", lw=1.5, color="#166534"))
    ax.text(0.76, 0.53, f"r=0.75 (WAT), 0.59 (BAT)\n{mtor_overlap_n}/85 shared genes\n(HMGCR, SQLE, LDLR, ...)", ha="center", fontsize=8)

    mediation_note = (
        f"Mediation (partial correlation): controlling for mTORC1 shrinks the raw HIF1A-vs-cholesterol(SPC1)\n"
        f"correlation by {mtor_wat['pct_shrinkage']:.0f}% in white adipose (r: {mtor_wat['raw_HIF1A_vs_SPC1_r']:.2f} -> {mtor_wat['partial_r_controlling_for_candidate']:.2f}) "
        f"and {mtor_bat['pct_shrinkage']:.0f}% in brown adipose (r: {mtor_bat['raw_HIF1A_vs_SPC1_r']:.2f} -> {mtor_bat['partial_r_controlling_for_candidate']:.2f})."
    )
    ax.text(0.5, 0.275, mediation_note, ha="center", va="top", fontsize=8.5,
            bbox=dict(boxstyle="round", facecolor="#f0fdf4", edgecolor="#166534"))

    secondary_note = (
        f"Secondary candidates (weaker or more limited support):\n"
        f"AMPK signaling -- BAT-specific mediation ({ampk_bat['pct_shrinkage']:.0f}% shrinkage, comparable to mTORC1's own BAT number) "
        f"but {ampk_overlap_n} shared genes with cholesterol set (activity-level only, not gene-level).\n"
        f"PPARA -- present in every tissue tested but modest mediation everywhere ({ppara_shrinkage.min():.0f}-{ppara_shrinkage.max():.0f}% shrinkage); only 2 shared genes (LPL, TRIB3).\n"
        f"FOXO -- not supported as a bridge (~0% or negative shrinkage), despite a nominal 4-gene TRRUST overlap that does not manifest statistically."
    )
    ax.text(0.5, 0.155, secondary_note, ha="center", va="top", fontsize=8,
            bbox=dict(boxstyle="round", facecolor="#f9fafb", edgecolor="#9ca3af"))

    caveat = (
        "Caveat: module-score correlations and partial correlations from bulk tissue data, not a formal causal mediation\n"
        "analysis (no exogenous perturbation of mTORC1/AMPK). The HIF1A-inhibits-mTORC1 sign and mTORC1-drives-cholesterol-\n"
        "biosynthesis gene overlap are both consistent with established literature (HIF1A/REDD1-TSC-mTORC1; mTORC1-SREBP\n"
        "lipogenesis), which supports plausibility but does not substitute for a perturbation experiment in this dataset."
    )
    ax.text(0.5, 0.005, caveat, ha="center", va="bottom", fontsize=7.5, style="italic", color="#4b5563")

    FIG_DIR = Path("figures")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "hif1a_cholesterol_bridge_network.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")


def run_bridge_analysis():
    print("=== Part 1: score AMPK/mTORC1 pathway proxies ===")
    score_pathway_proxies_per_tissue()

    print("\n=== Part 2: candidate bridge correlations ===")
    candidates = load_all_candidate_scores()
    bridge_report = bridge_correlation_test(candidates)

    print("\n=== Part 3: partial-correlation mediation test ===")
    mediation_report = mediation_test(candidates)

    print("\n=== Part 4: gene-level overlap for TF candidates and pathway proxies ===")
    tf_overlaps = {tf: gene_overlap_for_candidate(tf) for tf in TF_CANDIDATES}
    pathway_overlap_report = pathway_proxy_gene_overlap()

    print("\n=== Part 5: updated bridge network figure ===")
    plot_bridge_network(mediation_report, pathway_overlap_report)

    return bridge_report, mediation_report, tf_overlaps, pathway_overlap_report


if __name__ == "__main__":
    run_bridge_analysis()
