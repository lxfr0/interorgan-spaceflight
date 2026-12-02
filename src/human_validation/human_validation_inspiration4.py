"""Human astronaut validation, Tier 2 of the re-prioritized plan (mouse
bulk -> mouse single-cell -> human validation). OSD-570 (Inspiration4
PBMC snRNA/snATAC) turned out NOT to host a raw per-cell matrix
publicly -- only Seurat FindMarkers differential-expression tables per
cell type per comparison. That's a real limitation (no de novo per-cell
module scoring possible), but it directly answers the specific
question this project needs: does STAT1/STAT2/IRF9 change, and in which
PBMC cell type, after spaceflight? OSD-571 (plasma proteomics/
metabolomics) and OSD-575 (serum cytokine/clinical panels) fill in the
Factor1/HIF1A side and give a second, independent readout of the
interferon axis at the protein level.

Three parts, each testing one piece of the mouse "adaptation language"
in humans:
  1. STAT1/STAT2/IRF9 (Factor2/ISGF3) per PBMC cell type, from OSD-570's
     Seurat DE tables (I4-FP1: acute R+1 vs preflight; I4-FP2: all
     postflight vs preflight).
  2. HIF1A-pathway/glycolysis proxies (Factor1) from OSD-571: PGK1 and
     LDHA (canonical HIF1A/glycolysis target genes, both present in the
     ~1765-protein plasma panel; HIF1A/EPAS1/VEGFA/EPO themselves were
     not detected, a declared limitation of plasma proteomics coverage)
     plus Lactic Acid and Cholesterol from the metabolomics panel.
  3. Full interferon family + VEGF, longitudinally per astronaut, from
     OSD-575's Alamar NULISA panel (407 analytes, real per-sample
     concentrations, not a pre-computed DE table) -- IFNA1/IFNA13,
     IFNA2, IFNB1, IFNG, IFNL1, IFNW1, VEGFA/C/D. N=4 astronauts: this
     is exploratory, not a powered test, and reported as such.
"""

__author__ = "Alexander Rahman"
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

FIG_DIR = Path("figures")
PAPER_FIG_DIR = Path("paper/figures")

OSD570_DIR = Path("data/raw/OSD-570")
OSD571_DIR = Path("data/raw/OSD-571")
OSD575_DIR = Path("data/raw/OSD-575")
OUT_DIR = Path("results/human_validation")

STAT_ISGF3_GENES = ["STAT1", "STAT2", "IRF9"]
FACTOR1_PROTEINS = ["PGK1", "LDHA"]
FACTOR1_METABOLITES = ["Lactic Acid", "Cholesterol [M-H2O+H]+"]
INTERFERON_COLUMNS = {
    "IFNA1/IFNA13": "ifna1;_ifna13_concentration_npq",
    "IFNA2": "ifna2_concentration_npq",
    "IFNB1": "ifnb1_concentration_npq",
    "IFNG": "ifng_concentration_npq",
    "IFNL1": "ifnl1_concentration_npq",
    "IFNW1": "ifnw1_concentration_npq",
}
VEGF_COLUMNS = {"VEGFA": "vegfa_concentration_npq", "VEGFC": "vegfc_concentration_npq", "VEGFD": "vegfd_concentration_npq"}
PREFLIGHT_TIMEPOINTS = {"L-92", "L-44", "L-3"}
POSTFLIGHT_TIMEPOINTS = {"R+1", "R+45", "R+82", "R+194"}


def read_de_sheet(path: Path, sheet: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb[sheet]
    rows = list(ws.iter_rows(values_only=True))
    header_row = next(i for i, r in enumerate(rows) if r[0] in ("Gene", "ID"))
    header = rows[header_row]
    data = rows[header_row + 1:]
    return pd.DataFrame(data, columns=header)


def stat_isgf3_by_celltype() -> pd.DataFrame:
    path = OSD570_DIR / "GLDS-562_snRNA-Seq_PBMC_Gene_Expression_snRNA-seq_Processed_Data.xlsx"
    rows = []
    for sheet in ["I4-FP1", "I4-FP2"]:
        df = read_de_sheet(path, sheet)
        sub = df[df["Gene"].isin(STAT_ISGF3_GENES)]
        for _, r in sub.iterrows():
            rows.append({
                "comparison": sheet, "gene": r["Gene"], "cell_type": r["Cell Type"],
                "avg_log2FC": r["avg_log2FC"], "p_val_adj": r["p_val_adj"],
            })
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human1_stat_isgf3_by_celltype.csv", index=False)

    print("STAT1/STAT2/IRF9 log2FC by PBMC cell type (I4-FP1 = acute R+1 vs preflight; I4-FP2 = all postflight vs preflight):")
    print(report.sort_values(["comparison", "gene", "avg_log2FC"], ascending=[True, True, False]).to_string(index=False))
    return report


def factor1_proteomics_metabolomics() -> tuple[pd.DataFrame, pd.DataFrame]:
    prot_path = OSD571_DIR / "GLDS-563_proteomics_Plasma_Proteomics_Processed_Data.xlsx"
    prot_rows = []
    wb = openpyxl.load_workbook(prot_path, read_only=True)
    for sheet in wb.sheetnames:
        df = read_de_sheet(prot_path, sheet)
        sub = df[df["Gene"].isin(FACTOR1_PROTEINS)]
        for _, r in sub.iterrows():
            prot_rows.append({"comparison": sheet, "protein": r["Gene"], "logFC": r["logFC"],
                               "P.Value": r["P.Value"], "adj.P.Val": r["adj.P.Val"]})
    prot_report = pd.DataFrame(prot_rows)

    metab_path = OSD571_DIR / "GLDS-563_metabolomics_Plasma_Metabolomics_Processed_Data.xlsx"
    metab_rows = []
    wb2 = openpyxl.load_workbook(metab_path, read_only=True)
    for sheet in wb2.sheetnames:
        df = read_de_sheet(metab_path, sheet)
        sub = df[df["ID"].isin(FACTOR1_METABOLITES)]
        for _, r in sub.iterrows():
            metab_rows.append({"comparison": sheet, "metabolite": r["ID"], "logFC": r["logFC"],
                                "P.Value": r["P.Value"], "adj.P.Val": r["adj.P.Val"]})
    metab_report = pd.DataFrame(metab_rows)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prot_report.to_csv(OUT_DIR / "human2_factor1_proteomics.csv", index=False)
    metab_report.to_csv(OUT_DIR / "human2_factor1_metabolomics.csv", index=False)

    print("\nHIF1A/glycolysis proxy proteins (PGK1, LDHA) logFC, post- vs pre-flight:")
    print(prot_report.to_string(index=False))
    print("\nGlycolysis/cholesterol metabolites logFC, post- vs pre-flight:")
    print(metab_report.to_string(index=False))
    print("\n(Note: HIF1A, EPAS1, VEGFA, EPO were not detected in this ~1765-protein plasma panel -- a real coverage limitation, not a null result.)")
    return prot_report, metab_report


def parse_sample_name(name: str) -> tuple[str, str]:
    parts = name.split("_")
    subject = parts[0]
    timepoint = parts[-1]
    return subject, timepoint


def alamar_interferon_vegf_longitudinal() -> pd.DataFrame:
    df = pd.read_csv(OSD575_DIR / "LSDS-8_Multiplex_serum.immune.AlamarPanel_TRANSFORMED.csv", encoding="utf-8-sig")
    sample_col = "Sample ID" if "Sample ID" in df.columns else "Sample Name"
    df["subject"], df["timepoint"] = zip(*df[sample_col].map(parse_sample_name))
    df["phase"] = df["timepoint"].map(lambda t: "preflight" if t in PREFLIGHT_TIMEPOINTS else ("postflight" if t in POSTFLIGHT_TIMEPOINTS else "other"))

    analytes = {**INTERFERON_COLUMNS, **VEGF_COLUMNS}
    rows = []
    per_subject_rows = []
    for label, col in analytes.items():
        if col not in df.columns:
            print(f"  (column not found for {label}: {col})")
            continue
        pre = df[df["phase"] == "preflight"].groupby("subject")[col].mean()
        post = df[df["phase"] == "postflight"].groupby("subject")[col].mean()
        common = pre.index.intersection(post.index)
        pre_c, post_c = pre.loc[common], post.loc[common]
        # NPQ values are already log2-scale (Alamar NULISA convention, akin to Olink NPX) --
        # confirmed by the narrow ~10-16 range shared across analytes of very different absolute
        # abundance -- so the log2 fold change is the direct difference, not log2(post/pre).
        log2fc_per_subject = post_c - pre_c
        try:
            wstat, wp = stats.wilcoxon(post_c, pre_c)
        except ValueError:
            wp = float("nan")
        rows.append({
            "analyte": label, "n_subjects": len(common),
            "mean_pre": pre_c.mean(), "mean_post": post_c.mean(),
            "mean_log2FC_postvpre": log2fc_per_subject.mean(),
            "per_subject_log2FC": "; ".join(f"{s}={v:.2f}" for s, v in log2fc_per_subject.items()),
            "wilcoxon_p_Nis4_exploratory": wp,
        })
        for subject in common:
            per_subject_rows.append({
                "analyte": label, "subject": subject,
                "pre": pre_c.loc[subject], "post": post_c.loc[subject],
                "log2FC_postvpre": log2fc_per_subject.loc[subject],
            })
    report = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT_DIR / "human3_alamar_interferon_vegf_longitudinal.csv", index=False)

    per_subject_report = pd.DataFrame(per_subject_rows)
    per_subject_report.to_csv(OUT_DIR / "human3_alamar_per_subject.csv", index=False)

    print("\nAlamar panel: interferon family + VEGF, postflight vs preflight (N=4 astronauts, exploratory):")
    print(report.to_string(index=False))
    return report, per_subject_report


def plot_human_validation_summary(stat_report: pd.DataFrame, prot_report: pd.DataFrame,
                                   metab_report: pd.DataFrame, alamar_report: pd.DataFrame,
                                   alamar_per_subject: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.5))

    ax = axes[0]
    fp1 = stat_report[(stat_report["comparison"] == "I4-FP1") & (stat_report["gene"] == "STAT1")].sort_values("avg_log2FC")
    # The "PBMC Pseudobulk" cell-type label suggests one value per astronaut, but its own
    # adjusted p-value (4.65e-152 for this comparison) is just as inconsistent with a true
    # N=4-astronaut test as the CD8+/Other T Cell rows (2.27e-13, 8.97e-4) -- the smallest
    # two-sided p obtainable at N=4 anywhere else in this project is 0.125. Because the source
    # table's own adjusted p-values cannot be trusted to indicate real astronaut-level
    # significance for any row here, we do not color-code by them at all (a green/gray split
    # would still visually assert a significance judgement we cannot verify); every bar is a
    # single neutral color, hatched uniformly, with the source adjusted p-value given as a text
    # label instead so the number is visible without being encoded as a significance claim.
    bars = ax.barh(fp1["cell_type"], fp1["avg_log2FC"], color="#9ca3af")
    for bar in bars:
        bar.set_hatch("///")
        bar.set_edgecolor("white")
        bar.set_linewidth(0.5)
    xabsmax0 = fp1["avg_log2FC"].abs().max()
    for bar, p in zip(bars, fp1["p_val_adj"]):
        x = bar.get_width()
        label_x = x + (xabsmax0 * 0.04 if x >= 0 else -xabsmax0 * 0.04)
        ha = "left" if x >= 0 else "right"
        ax.text(label_x, bar.get_y() + bar.get_height() / 2, f"source adj.p={p:.1e}",
                 va="center", ha=ha, fontsize=8, color="#444444")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlim(-xabsmax0 * 0.3, xabsmax0 * 1.7)
    ax.set_xlabel("STAT1 avg_log2FC (R+1 vs preflight)")
    ax.set_title("Factor 2 (interferon component): STAT1 by PBMC cell type\n(only cell types passing Seurat's |log2FC|>=0.25 cutoff appear)\n"
                 "no bar is color-coded by significance: the source table's adjusted p-values are\n"
                 "far more extreme than any true N=4-astronaut test could produce, including for the\n"
                 "row labeled \"PBMC Pseudobulk\" -- no row's replication unit is verifiable (source\n"
                 "adj.p shown as text only, not as a significance judgement)")

    ax = axes[1]
    prot = prot_report[prot_report["comparison"] == "I4-FP2"]
    metab = metab_report[metab_report["comparison"] == "I4-FP2"]
    combined = pd.concat([
        prot.rename(columns={"protein": "marker"})[["marker", "logFC", "adj.P.Val"]],
        metab.rename(columns={"metabolite": "marker"})[["marker", "logFC", "adj.P.Val"]],
    ])
    colors2 = ["#166534" if p < 0.05 else "#9ca3af" for p in combined["adj.P.Val"]]
    # p-value goes in the y-tick label itself (its own auto-sized margin), not as
    # in-axes text: this panel's narrow width (3-across) plus a long category name
    # ("Cholesterol [M-H2O+H]+") left no room for in-plot annotations on negative
    # bars without them bleeding into the tick-label margin.
    tick_labels = [f"{m}  (adj.p={p:.3f})" for m, p in zip(combined["marker"], combined["adj.P.Val"])]
    bars2 = ax.barh(tick_labels, combined["logFC"], color=colors2)
    xabsmax = combined["logFC"].abs().max()
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlim(-xabsmax * 1.3, xabsmax * 1.3)
    ax.set_xlabel("logFC (all postflight vs preflight, I4-FP2)")
    ax.set_title("Factor1/HIF1A proxies: glycolysis protein +\nmetabolite markers (HIF1A/VEGFA/EPO not\ndetected in this plasma proteomics panel; n=4\nastronauts, source DE-table adjusted P shown)")

    ax = axes[2]
    order = alamar_report.sort_values("mean_log2FC_postvpre")
    analyte_order = list(order["analyte"])
    y_positions = {a: y for y, a in enumerate(analyte_order)}
    rng = np.random.default_rng(0)
    for analyte in analyte_order:
        y0 = y_positions[analyte]
        vals = alamar_per_subject.loc[alamar_per_subject["analyte"] == analyte, "log2FC_postvpre"]
        color = "#b45309" if analyte == "VEGFD" else "#1d4ed8"
        jitter = rng.uniform(-0.12, 0.12, size=len(vals))
        ax.scatter(vals, np.full(len(vals), y0) + jitter, s=32, color=color, edgecolor="black",
                   linewidth=0.4, alpha=0.85, zorder=3)
        ax.plot([vals.mean(), vals.mean()], [y0 - 0.22, y0 + 0.22], color=color, linewidth=2.2, zorder=4)
    ax.set_yticks(range(len(analyte_order)), analyte_order)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("log2FC per astronaut (postflight vs preflight, points=individual\nastronauts n=4, bar=mean)")
    xmax = alamar_per_subject["log2FC_postvpre"].abs().max()
    for analyte in analyte_order:
        p = order.loc[order["analyte"] == analyte, "wilcoxon_p_Nis4_exploratory"].iloc[0]
        ax.text(xmax * 1.15, y_positions[analyte], f"Wilcoxon P={p:.3f}", va="center", fontsize=7)
    ax.set_xlim(-xmax * 1.15, xmax * 1.85)
    ax.set_title("Serum interferon family + VEGF (Alamar NULISA), n=4\nastronauts. VEGFD (orange): 4/4 subjects same direction,\nWilcoxon P=0.125 (minimum possible at N=4)")

    fig.suptitle("Exploratory human astronaut comparison (Inspiration4): Factor1/Factor2 mouse signatures tested in OSD-570/571/575", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    PAPER_FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIG_DIR / "human_validation_inspiration4_summary.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nWrote {out_path}")
    for ext in ("pdf", "png"):
        paper_path = PAPER_FIG_DIR / f"suppfig_s1_human_validation.{ext}"
        fig.savefig(paper_path, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print(f"Wrote {paper_path}")


def run_human_validation():
    print("=== Part 1: STAT1/STAT2/IRF9 (Factor 2 interferon component) by PBMC cell type ===")
    stat_report = stat_isgf3_by_celltype()

    print("\n=== Part 2: HIF1A/glycolysis proxies (Factor1), proteomics + metabolomics ===")
    prot_report, metab_report = factor1_proteomics_metabolomics()

    print("\n=== Part 3: interferon family + VEGF, longitudinal (Alamar panel) ===")
    alamar_report, alamar_per_subject = alamar_interferon_vegf_longitudinal()

    print("\n=== Part 4: summary figure ===")
    plot_human_validation_summary(stat_report, prot_report, metab_report, alamar_report, alamar_per_subject)

    return stat_report, prot_report, metab_report, alamar_report, alamar_per_subject


if __name__ == "__main__":
    run_human_validation()
