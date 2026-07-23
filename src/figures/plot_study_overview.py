"""Regenerates paper/figures/fig1_study_overview.png (Fig. 1).

Rebuilt because no source script for the original figure was found in this
repository, and the original had three real errors: (1) said "8 tissues"
instead of 9; (2) labeled Factor 2 as an "Interferon / ISGF3" program built
on STAT1/STAT2/IRF9, when the full 19-regulator ranking actually puts HIF1A
and NF-kB above STAT1, with STAT2/IRF9 ranked 8th/9th (see Results); (3)
omitted OSD-574 (skin) from the human-dataset panel even though it is one of
five human datasets analyzed. Layout intentionally mirrors the original
(three panels: mouse discovery pipeline, the two factors, organs-to-cells-
to-humans), just with corrected content.

Run directly:
    python src/plot_study_overview.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT_PATH = Path("paper/figures/fig1_study_overview.png")


def draw_box(ax, xy, w, h, text, facecolor, title=None, fontsize=10.5, title_fontsize=12):
    x, y = xy
    box = FancyBboxPatch(
        (x, y), w, h, boxstyle="square,pad=0", facecolor=facecolor,
        edgecolor="#374151", linewidth=1.3, zorder=2,
    )
    ax.add_patch(box)
    ty = y + h - 0.14 if title else y + h / 2
    if title:
        ax.text(x + w / 2, y + h - 0.14, title, ha="center", va="top",
                fontsize=title_fontsize, fontweight="bold", zorder=3)
        ax.text(x + w / 2, y + h / 2 - 0.05, text, ha="center", va="center",
                fontsize=fontsize, zorder=3, linespacing=1.6)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fontsize, zorder=3, linespacing=1.6)
    return {"x": x, "y": y, "w": w, "h": h, "cx": x + w / 2, "cy": y + h / 2}


def arrow(ax, b1, b2, direction="down"):
    if direction == "down":
        p1 = (b1["cx"], b1["y"])
        p2 = (b2["cx"], b2["y"] + b2["h"])
    else:
        p1 = (b1["x"] + b1["w"], b1["cy"])
        p2 = (b2["x"], b2["cy"])
    ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=14,
                                  linewidth=1.4, color="#374151", zorder=2))


def main():
    fig, ax = plt.subplots(figsize=(20, 12.5))
    ax.set_xlim(0, 20)
    ax.set_ylim(2.2, 15.6)
    ax.axis("off")

    ax.text(10, 15.35, "Study overview: from mouse multi-organ discovery to cell-type expression context to exploratory human comparison",
            ha="center", fontsize=17, fontweight="bold")

    # ---- Panel a: mouse discovery pipeline ----
    ax.text(0.3, 14.7, "a", fontsize=20, fontweight="bold")
    ax.text(4.5, 14.7, "Mouse multi-organ discovery", fontsize=13, fontweight="bold", ha="center")
    grey = "#f3f4f6"
    b1 = draw_box(ax, (1.5, 13.0), 6, 1.1, "Spaceflight\n(OSD-457, 24 mice,\nWT + Nrf2-KO)", grey)
    b2 = draw_box(ax, (1.5, 11.4), 6, 1.1,
                  "Nine tissues profiled\n(six complete-coverage tissues\nused for primary discovery)", grey)
    b3 = draw_box(ax, (1.5, 9.8), 6, 1.1, "Pathway/program scoring\n+ MOFA+ latent-factor model", grey)
    b4 = draw_box(ax, (1.5, 8.2), 6, 1.1,
                  "Two flight-associated\nadaptation axes\n(one robust across sensitivity checks,\none more tissue/QC-dependent -- see b)", grey)
    arrow(ax, b1, b2)
    arrow(ax, b2, b3)
    arrow(ax, b3, b4)

    # ---- Panel b: the two factors ----
    ax.text(10.6, 14.7, "b", fontsize=20, fontweight="bold")
    ax.text(15, 14.7, "Two adaptation axes", fontsize=13, fontweight="bold", ha="center")
    f1 = draw_box(
        ax, (10.6, 10.7), 3.9, 3.5,
        "HIF1A-associated\nstress program\n• hypoxia / glycolysis\n"
        "• SREBF2 / cholesterol\n• most highly expressed\n  in myeloid cells\n"
        "• robust to tissue exclusion,\n  QC choice, and re-seeding",
        "#dce8f7", title="Factor 1", fontsize=10, title_fontsize=13,
    )
    f2 = draw_box(
        ax, (15.1, 10.7), 4.3, 3.5,
        "White-adipose-centered\ninflammatory/interferon program\n"
        "• top correlates: HIF1A, NF-κB,\n  STAT1 (full 19-regulator panel)\n"
        "• STAT1/STAT2 strong in\n  white adipose tissue\n• most highly expressed\n  in T cells\n"
        "• weakens without QC step or\n  with white adipose excluded",
        "#fdf1d6", title="Factor 2", fontsize=10, title_fontsize=13,
    )
    ax.text(15, 9.9,
            "Distinct latent factors (fitted-score correlation $r$=0.18; permutation $p$=0.0065 and 0.0085,\n"
            "BH-corrected $q$=0.0212 for each); no evidence of genotype or genotype-by-flight association for either.",
            ha="center", fontsize=10.5, style="italic", color="#444444", linespacing=1.6)

    # ---- Panel c: organs to cells to humans ----
    ax.text(0.3, 7.0, "c", fontsize=20, fontweight="bold")
    ax.text(10, 7.0, "From organs to cell-type context to exploratory human comparison", fontsize=13, fontweight="bold", ha="center")

    c_y, c_h, c_w, gap = 4.4, 2.3, 4.1, 0.5
    xs = [0.5, 0.5 + (c_w + gap), 0.5 + 2 * (c_w + gap), 0.5 + 3 * (c_w + gap)]
    c1 = draw_box(ax, (xs[0], c_y), c_w, c_h,
                  "Mouse organs\n(bulk RNA-seq)\nOSD-457\nnine tissues: liver, adipose,\nspleen, bone, brain, kidney",
                  "#e5e7eb", fontsize=10)
    c2 = draw_box(ax, (xs[1], c_y), c_w, c_h,
                  "Mouse single cells\n(bone marrow scRNA-seq)\nOSD-402 / OSD-403\n168,245 cells, 10\nannotated populations",
                  "#dbeafe", fontsize=10)
    c3 = draw_box(ax, (xs[2], c_y), c_w, c_h,
                  "Human astronauts\n(blood / plasma / serum / skin)\nOSD-569, 570, 571, 574, 575\nno matched multi-organ\nsampling available",
                  "#fde68a", fontsize=10)
    c4 = draw_box(ax, (xs[3], c_y), c_w, c_h,
                  "Component-level,\nexploratory conservation\ncholesterol ↑ (the one adjusted-\nsignificant result); STAT1 rows have an\nunverified replication unit; module\npermutation tests fail BH correction;\nHIF1A/glycolysis largely null",
                  "#bbf7d0", fontsize=10)
    for a, b in [(c1, c2), (c2, c3), (c3, c4)]:
        arrow(ax, a, b, direction="right")

    ax.text(10, 3.6,
            "Because astronauts cannot undergo invasive multi-organ biopsy, no human dataset offers organ-matched sampling;\n"
            "human analyses therefore test conservation of mouse-derived molecular programs, not organ-to-organ correspondence.",
            ha="center", fontsize=11, style="italic", color="#444444", linespacing=1.6)

    for ext in ("pdf", "png"):
        out_path = OUT_PATH.with_suffix(f".{ext}")
        fig.savefig(out_path, dpi=300 if ext == "png" else None, facecolor="white", bbox_inches="tight")
        print("Wrote", out_path)
    plt.close(fig)


if __name__ == "__main__":
    main()
