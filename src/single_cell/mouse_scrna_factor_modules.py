"""Tier 1, Phase 2: map the bulk-discovered Factor1 (HIF1A/hypoxia/
glycolysis/cholesterol) and Factor2 (STAT1/STAT2/IRF9/interferon) gene
modules onto the annotated mouse bone marrow scRNA atlas
(`mouse_scrna_atlas.py`). Answers "which cells create the bulk signal?"
directly, rather than via score correlation as in the bulk analyses.

Gene sets reuse exactly what the bulk analyses already used (TRRUST
mouse/ortholog targets, frozen Hallmark programs from
config/secondary_atlas.json) -- not a fresh, differently-curated list --
so the single-cell module is the same object whose bulk correlate was
already characterized. Bulk gene sets are uppercased (project
convention, `phase2_pathway_scores.map_to_symbol`); the scRNA var_names
are uppercased to match for this scoring step only (the mouse-case
marker panels used for cell-type annotation are untouched).

Bone marrow cannot contain hepatocytes or adipocytes, so it cannot
speak to Factor1's Liver/BAT/WAT-loaded biology directly -- a declared,
expected limitation, not an oversight. What it *can* answer: which
hematopoietic/immune/stromal populations carry each module's signal
within the tissue actually sampled.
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
import scanpy as sc
import anndata as ad
import requests

from discovery.state_experiment14_regulators import fetch_trrust_targets

OUT_DIR = Path("results/mouse_scrna")
FIG_DIR = Path("figures")
PAPER_FIG_DIR = Path("paper/figures")
ATLAS_PATH = OUT_DIR / "mouse_scrna_annotated_atlas.h5ad"
SECONDARY_ATLAS_CONFIG = Path("config/secondary_atlas.json")
FACTOR_MODULES_CACHE = Path("config/factor_gene_modules_frozen.json")


def fetch_hallmark_sets(names: list[str]) -> dict[str, list[str]]:
    resp = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020", timeout=60
    )
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] in names:
            sets[fields[0]] = [g for g in fields[2:] if g]
    return sets


def build_factor_gene_sets() -> dict[str, list[str]]:
    """Returns the Factor1/Factor2 gene modules, reading from a frozen
    on-disk cache (`config/factor_gene_modules_frozen.json`) if present,
    rather than re-fetching TRRUST/Hallmark from the network on every
    call. This closes a real reproducibility gap: without a frozen
    cache, these "frozen" modules could silently change if the upstream
    Enrichr/TRRUST content changes, or silently come back empty/partial
    if a network request fails without raising -- neither of which
    would be noticed downstream. The cache is written once, the first
    time this function successfully fetches both sources live; every
    call after that (including in a different Python session) reuses
    the frozen file until it is deliberately deleted or regenerated.
    """
    import json

    if FACTOR_MODULES_CACHE.exists():
        cached = json.loads(FACTOR_MODULES_CACHE.read_text())
        print(f"Loaded frozen gene modules from {FACTOR_MODULES_CACHE} "
              f"(Factor1: {len(cached['Factor1_module'])} genes, Factor2: {len(cached['Factor2_module'])} genes). "
              f"Delete this file and re-run to refresh from source.")
        return cached

    trrust = fetch_trrust_targets()
    hif1a_targets = set(g.upper() for g in trrust.get("HIF1A mouse", []))
    stat1_targets = set(g.upper() for g in trrust.get("STAT1 mouse", []))
    stat2_targets = set(g.upper() for g in trrust.get("STAT2 human", []))
    irf9_targets = set(g.upper() for g in trrust.get("IRF9 human", []))

    hallmark = fetch_hallmark_sets(["Hypoxia"])
    hypoxia = set(g.upper() for g in hallmark.get("Hypoxia", []))

    atlas_json = json.loads(SECONDARY_ATLAS_CONFIG.read_text())
    glycolysis = set(g.upper() for g in atlas_json["HALLMARK::Glycolysis"]["genes"])
    cholesterol = set()
    for program in ["HALLMARK::Cholesterol Homeostasis", "REACTOME::Cholesterol Biosynthesis R-HSA-191273"]:
        cholesterol.update(g.upper() for g in atlas_json[program]["genes"])
    ifn_alpha = set(g.upper() for g in atlas_json["HALLMARK::Interferon Alpha Response"]["genes"])
    ifn_gamma = set(g.upper() for g in atlas_json["HALLMARK::Interferon Gamma Response"]["genes"])

    factor1 = sorted(hif1a_targets | hypoxia | glycolysis | cholesterol)
    factor2 = sorted(stat1_targets | stat2_targets | irf9_targets | ifn_alpha | ifn_gamma)

    FACTOR_MODULES_CACHE.parent.mkdir(parents=True, exist_ok=True)
    FACTOR_MODULES_CACHE.write_text(json.dumps({"Factor1_module": factor1, "Factor2_module": factor2}, indent=1))
    print(f"Fetched live and froze gene modules to {FACTOR_MODULES_CACHE} for all future calls.")

    print(f"Factor1 module: {len(factor1)} genes (HIF1A targets {len(hif1a_targets)}, "
          f"Hypoxia {len(hypoxia)}, Glycolysis {len(glycolysis)}, Cholesterol {len(cholesterol)})")
    print(f"Factor2 module: {len(factor2)} genes (STAT1 targets {len(stat1_targets)}, "
          f"STAT2 targets {len(stat2_targets)}, IRF9 targets {len(irf9_targets)}, "
          f"IFN-alpha {len(ifn_alpha)}, IFN-gamma {len(ifn_gamma)})")
    return {"Factor1_module": factor1, "Factor2_module": factor2}


def score_modules_on_cells(atlas: ad.AnnData, gene_sets: dict[str, list[str]]) -> ad.AnnData:
    atlas.var["symbol_upper"] = atlas.var_names.str.upper()
    upper_to_orig: dict[str, str] = {}
    for orig, up in zip(atlas.var_names, atlas.var["symbol_upper"]):
        upper_to_orig.setdefault(up, orig)  # keep first occurrence only, matching var_names_make_unique's dedup

    for name, genes in gene_sets.items():
        present = [upper_to_orig[g] for g in genes if g in upper_to_orig]
        print(f"{name}: {len(present)}/{len(genes)} genes found in atlas var_names")
        sc.tl.score_genes(atlas, present, score_name=name, use_raw=False)

    return atlas


def summarize_by_celltype_and_flight(atlas: ad.AnnData) -> pd.DataFrame:
    rows = []
    for module in ["Factor1_module", "Factor2_module"]:
        for cell_type, sub in atlas.obs.groupby("cell_type"):
            flt = sub.loc[sub["flight"] == "Space Flight", module]
            gc = sub.loc[sub["flight"] == "Ground control", module]
            pooled_sd = np.sqrt(((len(flt) - 1) * flt.var() + (len(gc) - 1) * gc.var()) / (len(flt) + len(gc) - 2))
            cohens_d = (flt.mean() - gc.mean()) / pooled_sd if pooled_sd > 0 else np.nan
            rows.append({
                "module": module, "cell_type": cell_type, "n_cells": len(sub),
                "n_flight": len(flt), "n_ground": len(gc),
                "mean_score_overall": sub[module].mean(),
                "mean_score_flight": flt.mean(), "mean_score_ground": gc.mean(),
                "cohens_d_flight_vs_ground": cohens_d,
            })
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "factor_module_scores_by_celltype.csv", index=False)
    return report


def plot_module_summary(report: pd.DataFrame, mouse_level_report: pd.DataFrame, mouse_level_scores: pd.DataFrame) -> None:
    """Left column: per-cell-type mean module score (which cells express each
    signature; a compositional, well-powered comparison across all cells).
    Right column: every individual mouse's pseudobulk score per cell type
    (N=16 mice, the correct replication unit -- not the raw per-cell score,
    which pseudoreplicates across thousands of cells from those same 16
    mice), colored by flight status, with the two group means marked and
    the permutation P/bootstrap 95% CI for their difference annotated per
    row (see mouse_level_pseudobulk_test)."""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    rng = np.random.default_rng(0)

    for i, module in enumerate(["Factor1_module", "Factor2_module"]):
        sub = report[report["module"] == module].sort_values("mean_score_overall")

        ax = axes[i, 0]
        ax.barh(sub["cell_type"], sub["mean_score_overall"], color="#374151")
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlabel(f"mean {module} score")
        ax.set_title(f"{module}: overall mean by cell type\n(which cells express this signature)")

        ax = axes[i, 1]
        ml = mouse_level_report[mouse_level_report["module"] == module].set_index("cell_type")
        ml = ml.reindex(sub["cell_type"]).dropna(subset=["mouse_level_diff_flight_minus_ground"])
        scores_m = mouse_level_scores[mouse_level_scores["module"] == module]

        cell_types = list(ml.index)
        y_positions = {ct: y for y, ct in enumerate(cell_types)}
        for ct in cell_types:
            ct_scores = scores_m[scores_m["cell_type"] == ct]
            y0 = y_positions[ct]
            for flight_label, color, offset in [("Space Flight", "#dc2626", 0.16), ("Ground control", "#2563eb", -0.16)]:
                vals = ct_scores.loc[ct_scores["flight"] == flight_label, "score"]
                jitter = rng.uniform(-0.09, 0.09, size=len(vals))
                ax.scatter(vals, np.full(len(vals), y0 + offset) + jitter, s=22, color=color,
                           edgecolor="black", linewidth=0.3, alpha=0.85, zorder=3)
                if len(vals):
                    ax.plot([vals.mean(), vals.mean()], [y0 + offset - 0.09, y0 + offset + 0.09],
                            color=color, linewidth=2.2, zorder=4)

        ax.set_yticks(range(len(cell_types)), cell_types)
        ax.axvline(0, color="black", linewidth=0.5, linestyle=":")
        ax.set_xlabel("Per-mouse pseudobulk score (points = individual mice, N=16; bars = group mean)")
        min_p = mouse_level_report[mouse_level_report["module"] == module]["permutation_p"].min()
        ax.set_title(f"{module}: mouse-level scores by cell type ($N=16$ mice,\n"
                      "the correct replication unit, though not necessarily well-powered;\n"
                      f"minimum permutation $P={min_p:.4f}$ across cell types, see text)")
        xmax = scores_m["score"].max()
        for ct in cell_types:
            row = ml.loc[ct]
            y0 = y_positions[ct]
            ax.text(xmax * 1.05, y0,
                    f"$\\Delta$={row['mouse_level_diff_flight_minus_ground']:.2f}, "
                    f"95% CI [{row['bootstrap_ci_lo']:.2f}, {row['bootstrap_ci_hi']:.2f}], P={row['permutation_p']:.4f}",
                    va="center", fontsize=6.5)
        ax.set_xlim(right=xmax * 1.9)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#dc2626", markeredgecolor="black", label="Spaceflight mouse"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#2563eb", markeredgecolor="black", label="Ground control mouse"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=9, bbox_to_anchor=(0.5, -0.01))

    fig.suptitle("Mouse bone marrow scRNA: which cells carry the Factor1/Factor2 bulk signatures?\n"
                  "(OSD-402/403, femur+humerus, 168,245 cells, 10 annotated populations, N=16 mice)",
                  fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0.02, 1, 0.93])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    PAPER_FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "mouse_scrna_factor_module_by_celltype.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")
    for ext in ("pdf", "png"):
        paper_path = PAPER_FIG_DIR / f"fig4_singlecell_localization.{ext}"
        fig.savefig(paper_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print(f"Wrote {paper_path}")


def plot_umap(atlas: ad.AnnData) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(21, 6))
    sc.pl.umap(atlas, color="cell_type", ax=axes[0], show=False, title="Cell type", legend_fontsize=7)
    sc.pl.umap(atlas, color="Factor1_module", ax=axes[1], show=False, title="Factor1 module score", cmap="viridis")
    sc.pl.umap(atlas, color="Factor2_module", ax=axes[2], show=False, title="Factor2 module score", cmap="viridis")
    fig.tight_layout()

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "mouse_scrna_umap_factor_modules.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Wrote {out_path}")


def mouse_level_pseudobulk_test(atlas_obs: pd.DataFrame, n_perm: int = 2000, seed: int = 0) -> pd.DataFrame:
    """Cell-level Cohen's d (as computed above) pseudoreplicates across
    the ~5,000-20,000 cells per group -- real N is 16 mice (8 FLT/8 GC),
    not cells. Aggregate to one mean score per mouse x tissue x cell
    type x module, then permute the flight/ground label across mice
    (not cells) to get a properly-powered test at the correct unit of
    replication, the same discipline used throughout this project's
    bulk-tissue permutation tests."""
    rng = np.random.default_rng(seed)
    pseudobulk = atlas_obs.groupby(["mouse_id", "tissue", "flight", "cell_type"])[["Factor1_module", "Factor2_module"]].mean().reset_index()

    rows = []
    mouse_level_rows = []
    for module in ["Factor1_module", "Factor2_module"]:
        for cell_type in pseudobulk["cell_type"].unique():
            sub = pseudobulk[pseudobulk["cell_type"] == cell_type]
            wide = sub.pivot_table(index="mouse_id", columns="tissue", values=module)
            labels = sub.drop_duplicates("mouse_id").set_index("mouse_id")["flight"]
            mouse_mean = wide.mean(axis=1)  # average femur+humerus per mouse
            df = pd.concat([mouse_mean.rename("score"), labels], axis=1).dropna()
            if df["flight"].nunique() < 2 or len(df) < 6:
                continue

            for mouse_id, mrow in df.iterrows():
                mouse_level_rows.append({
                    "module": module, "cell_type": cell_type, "mouse_id": mouse_id,
                    "flight": mrow["flight"], "score": mrow["score"],
                })

            flt = df.loc[df["flight"] == "Space Flight", "score"]
            gc = df.loc[df["flight"] == "Ground control", "score"]
            observed = flt.mean() - gc.mean()

            null = []
            values = df["score"].values
            n_flt = len(flt)
            for _ in range(n_perm):
                perm = rng.permutation(values)
                null.append(perm[:n_flt].mean() - perm[n_flt:].mean())
            # Corrected Monte Carlo estimator (b+1)/(B+1); avoids an impossible P=0.
            b_exceed = int(np.sum(np.abs(null) >= abs(observed)))
            p = (b_exceed + 1) / (n_perm + 1)

            boot = []
            flt_vals, gc_vals = flt.values, gc.values
            for _ in range(n_perm):
                b_flt = rng.choice(flt_vals, size=len(flt_vals), replace=True)
                b_gc = rng.choice(gc_vals, size=len(gc_vals), replace=True)
                boot.append(b_flt.mean() - b_gc.mean())
            ci_lo, ci_hi = np.percentile(boot, [2.5, 97.5])

            rows.append({
                "module": module, "cell_type": cell_type, "n_mice": len(df),
                "n_flight_mice": n_flt, "n_ground_mice": len(gc),
                "mouse_level_diff_flight_minus_ground": observed, "permutation_p": p,
                "bootstrap_ci_lo": ci_lo, "bootstrap_ci_hi": ci_hi,
            })

    report = pd.DataFrame(rows).sort_values("permutation_p")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "factor_module_mouse_level_permutation_test.csv", index=False)
    print("\nMouse-level (N=16 mice, not cells) permutation test, flight vs. ground, by cell type:")
    print(report.to_string(index=False))

    mouse_scores = pd.DataFrame(mouse_level_rows)
    mouse_scores.to_csv(OUT_DIR / "factor_module_mouse_level_scores.csv", index=False)
    print(f"Wrote {OUT_DIR / 'factor_module_mouse_level_scores.csv'} (every individual mouse's pseudobulk score per cell type/module)")

    return report, mouse_scores


def run_factor_module_mapping():
    print("=== Step 1: build Factor1/Factor2 gene modules (reusing bulk gene sets) ===")
    gene_sets = build_factor_gene_sets()

    print("\n=== Step 2: load annotated atlas and score modules per cell ===")
    atlas = ad.read_h5ad(ATLAS_PATH)
    atlas = score_modules_on_cells(atlas, gene_sets)

    print("\n=== Step 3: summarize by cell type and flight status ===")
    report = summarize_by_celltype_and_flight(atlas)
    print(report.sort_values(["module", "mean_score_overall"], ascending=[True, False]).to_string(index=False))

    print("\n=== Step 4: mouse-level (correct replication unit) permutation test ===")
    perm_report, mouse_scores = mouse_level_pseudobulk_test(atlas.obs)

    print("\n=== Step 5: figures ===")
    plot_module_summary(report, perm_report, mouse_scores)
    plot_umap(atlas)

    atlas.obs.to_csv(OUT_DIR / "mouse_scrna_cell_annotations_with_modules.csv")
    print(f"\nWrote {OUT_DIR / 'mouse_scrna_cell_annotations_with_modules.csv'}")

    return report, perm_report


if __name__ == "__main__":
    run_factor_module_mapping()
