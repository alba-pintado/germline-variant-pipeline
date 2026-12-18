"""Draws docs/pipeline_flowchart.png (run: python scripts/draw_flowchart.py)."""
import logging

import matplotlib

matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.family"] = ["SF Pro Display", "Inter", "Helvetica Neue", "Arial", "DejaVu Sans"]
GARNET, FUCHSIA, PINK, TINT, BORDER, INK, MUTED = (
    "#7B1E3A", "#D6187A", "#F4A6C1", "#FDF3F7", "#E8D3DB", "#3A1220", "#7A5562")

COLUMNS = [
    ("DATA PRE-PROCESSING", [
        (None, "Paired-end FASTQ", "Illumina"),
        ("01", "Read QC", "FastQC"),
        ("02", "Alignment", "BWA-MEM · samtools"),
        ("03", "Mark duplicates", "GATK MarkDuplicates"),
        ("04", "Base recalibration", "GATK BQSR · dbSNP, Mills"),
    ]),
    ("VARIANT DISCOVERY", [
        ("05", "Variant calling", "HaplotypeCaller · GVCF"),
        ("06", "Joint genotyping", "GenotypeGVCFs"),
        ("07", "Hard filtering", "VariantFiltration · DP, GQ"),
        ("08", "Normalisation", "bcftools norm"),
    ]),
    ("ANNOTATION & REPORTING", [
        ("09", "Annotation", "Ensembl VEP · gnomAD"),
        ("10", "Report", "Variant table · MultiQC"),
        (None, "Annotated VCF", "+ summary and figures"),
    ]),
]

COL_W, GAP, BOX_W, BOX_H, STEP = 3.5, 0.55, 3.05, 0.72, 1.02
TOP = 5.6
fig, ax = plt.subplots(figsize=(12.2, 6.4))
ax.set_xlim(-0.1, 3 * COL_W + 2 * GAP + 0.1)
ax.set_ylim(-0.25, TOP + 0.55)
ax.axis("off")

for c, (title, steps) in enumerate(COLUMNS):
    x0 = c * (COL_W + GAP)
    panel_h = 0.55 + max(len(s) for _, s in COLUMNS) * STEP - 0.05
    ax.add_patch(FancyBboxPatch((x0, TOP - panel_h + 0.35), COL_W, panel_h,
                                boxstyle="round,pad=0,rounding_size=0.18", fc=TINT, ec="none"))
    ax.text(x0 + 0.22, TOP + 0.08, f"{c + 1}", color="white", fontsize=10, fontweight="bold",
            ha="center", va="center",
            bbox=dict(boxstyle="circle,pad=0.28", fc=FUCHSIA, ec="none"))
    ax.text(x0 + 0.45, TOP + 0.08, title, color=FUCHSIA, fontsize=11, fontweight="bold", va="center")

    cx = x0 + COL_W / 2
    for i, (num, name, tool) in enumerate(steps):
        y = TOP - 0.55 - i * STEP
        terminal = num is None
        ax.add_patch(FancyBboxPatch((cx - BOX_W / 2, y - BOX_H / 2), BOX_W, BOX_H,
                                    boxstyle="round,pad=0,rounding_size=0.12",
                                    fc=GARNET if terminal else "white",
                                    ec=GARNET if terminal else BORDER, lw=1.1))
        if num:
            ax.text(cx - BOX_W / 2 + 0.2, y + 0.12, num, color=FUCHSIA, fontsize=11, fontweight="bold", va="center")
        tx = cx - BOX_W / 2 + (0.62 if num else 0.2)
        ax.text(tx, y + 0.12, name, color="white" if terminal else INK, fontsize=12.5, fontweight="bold", va="center")
        ax.text(tx, y - 0.15, tool, color=PINK if terminal else MUTED, fontsize=10, va="center")
        if i < len(steps) - 1:
            ax.annotate("", xy=(cx, y - BOX_H / 2 - (STEP - BOX_H) + 0.02), xytext=(cx, y - BOX_H / 2),
                        arrowprops=dict(arrowstyle="-|>", color=GARNET, lw=1.1, mutation_scale=10))

    # arrow to next column
    if c < 2:
        ax.annotate("", xy=(x0 + COL_W + GAP - 0.08, TOP + 0.08), xytext=(x0 + COL_W + 0.08, TOP + 0.08),
                    arrowprops=dict(arrowstyle="-|>", color=PINK, lw=1.6, mutation_scale=12))

fig.savefig("docs/pipeline_flowchart.png", dpi=220, bbox_inches="tight", pad_inches=0.15, facecolor="white")
