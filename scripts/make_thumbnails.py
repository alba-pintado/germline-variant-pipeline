"""
Builds small previews of what each stage produces, used in the flowchart:
FastQC quality plot, an IGV-style read pileup, VCF records, the VEP-annotated
variant table and the summary figure.

Run after the pipeline:  python scripts/make_thumbnails.py
Writes PNGs to docs/example_output/thumbs/.
"""
import gzip
import logging
import shutil
import subprocess
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

plt.rcParams["font.family"] = ["SF Pro Display", "Inter", "Helvetica Neue", "Arial", "DejaVu Sans"]
OUT = Path("docs/example_output/thumbs")
OUT.mkdir(parents=True, exist_ok=True)
GARNET, FUCHSIA, PINK, INK = "#7B1E3A", "#D6187A", "#F4A6C1", "#3A1220"
BASE_COL = {"A": "#2E9E44", "C": "#2B6CD6", "G": "#D18B00", "T": "#D12B2B"}
SAMPLE = "sample_B"
LOCUS = ("chr21", 15847750)  # USP25 heterozygous missense variant


def fastqc():
    """Per-base quality from fastqc_data.txt, redrawn FastQC-style in the project palette."""
    z = zipfile.ZipFile(f"results/qc/fastqc/{SAMPLE}_R1_fastqc.zip")
    name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
    lines = z.read(name).decode().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(">>Per base sequence quality"))
    rows = []
    for l in lines[i + 2:]:
        if l.startswith(">>END_MODULE"):
            break
        rows.append(l.split("\t"))
    pos = range(1, len(rows) + 1)
    mean, med, q10, q90 = ([float(r[k]) for r in rows] for k in (1, 2, 5, 6))
    fig, ax = plt.subplots(figsize=(4.2, 2.6))
    for lo, hi, c in ((0, 20, "#F9DDE6"), (20, 28, "#FCEEF3"), (28, 42, "#FFFFFF")):
        ax.axhspan(lo, hi, color=c, lw=0)
    ax.fill_between(pos, q10, q90, color=PINK, alpha=0.8, lw=0, label="10th-90th pct")
    ax.plot(pos, med, color=GARNET, lw=1.2, label="median")
    ax.plot(pos, mean, color=FUCHSIA, lw=1.2, ls="--", label="mean")
    ax.set(ylim=(0, 42), xlim=(1, len(rows)), xlabel="Position in read", ylabel="Phred score")
    ax.set_title("Per-base sequence quality", fontsize=9, fontweight="bold", color=INK, loc="left")
    ax.tick_params(labelsize=7); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
    ax.legend(fontsize=6.5, frameon=False, loc="lower left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(OUT / "fastqc.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def pileup(flank=30):
    """IGV-style view: coverage track, reference and reads, mismatches coloured."""
    chrom, pos = LOCUS
    start, end = pos - flank, pos + flank
    ref = subprocess.run(["samtools", "faidx", "resources/genome/genome.fasta", f"{chrom}:{start}-{end}"],
                         capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    sam = subprocess.run(["samtools", "view", "-F", "0xD04", f"results/bam/{SAMPLE}.recal.bam", f"{chrom}:{pos}-{pos}"],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    reads = []
    for line in sam[:22]:
        f = line.split("\t")
        rstart, cigar, seq = int(f[3]), f[5], f[9]
        if any(op in cigar for op in "IDNSH"):
            continue  # keep the preview simple: ungapped reads only
        reads.append((rstart, seq))
    fig, ax = plt.subplots(figsize=(4.2, 2.6))
    width = end - start + 1
    cov = [sum(1 for s, q in reads if s <= start + i < s + len(q)) for i in range(width)]
    mx = max(cov) or 1
    for i, c in enumerate(cov):
        ax.add_patch(Rectangle((i, 0), 1, 1.6 * c / mx, color="#C9B3BC" if start + i != pos else FUCHSIA, lw=0))
    for i, b in enumerate(ref):
        ax.add_patch(Rectangle((i, -0.9), 1, 0.6, color=BASE_COL.get(b, "grey"), lw=0))
    for row, (s, q) in enumerate(reads):
        y = -1.6 - row * 0.62
        x0, x1 = max(s, start), min(s + len(q) - 1, end)
        ax.add_patch(Rectangle((x0 - start, y), x1 - x0 + 1, 0.48, color="#E6DDE1", lw=0))
        for gpos in range(x0, x1 + 1):
            b = q[gpos - s]
            if b != ref[gpos - start]:
                ax.add_patch(Rectangle((gpos - start, y), 1, 0.48, color=BASE_COL.get(b, "grey"), lw=0))
    ax.axvline(pos - start + 0.5, color=GARNET, lw=0.8, ls=(0, (2, 2)))
    ax.text(0, 2.0, f"{chrom}:{pos:,}  ·  USP25 T>A", fontsize=8, color=INK, fontweight="bold")
    ax.set_xlim(0, width)
    ax.set_ylim(-1.6 - len(reads) * 0.62, 2.4)
    ax.axis("off")
    fig.savefig(OUT / "pileup.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def text_card(lines, path, header_rows=1, width=4.2, fs=6.6):
    fig, ax = plt.subplots(figsize=(width, 0.25 + 0.22 * len(lines)))
    ax.set_facecolor("#1F0A12")
    fig.patch.set_facecolor("#1F0A12")
    for i, line in enumerate(lines):
        ax.text(0.03, 1 - (i + 0.6) / (len(lines) + 0.4), line, family="monospace", fontsize=fs,
                color=PINK if i < header_rows else "#F6E9EE", transform=ax.transAxes, va="top")
    ax.axis("off")
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def vcf():
    rows = []
    with gzip.open("results/vcf/cohort.pass.vcf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                rows.append("#CHROM  POS        REF ALT QUAL    FILTER  A    B")
                continue
            gts = [s.split(":")[0] for s in f[9:11]]
            rows.append(f"{f[0]}   {f[1]:<10} {f[3][:3]:<3} {f[4][:3]:<3} {float(f[5]):<7.1f} {f[6]:<7} {gts[0]:<4} {gts[1]}")
            if len(rows) >= 10:
                break
    text_card(rows, OUT / "vcf.png")


def table():
    df = pd.read_csv("results/report/variants.tsv", sep="\t")
    df = df[df["impact"].isin(["HIGH", "MODERATE"])].drop_duplicates(["chrom", "pos"])
    rows = ["GENE     CONSEQUENCE   PROTEIN          GT"]
    for _, r in df.head(8).iterrows():
        prot = str(r["hgvsp"]).split(":")[-1] if pd.notna(r["hgvsp"]) else ""
        rows.append(f"{r['gene']:<8} {r['consequence'].replace('_variant', ''):<13} {prot:<16} {r['genotype']}")
    text_card(rows, OUT / "table.png")


def summary():
    shutil.copy("results/report/variant_summary.png", OUT / "summary.png")


if __name__ == "__main__":
    fastqc(); pileup(); vcf(); table(); summary()
    print("thumbnails written to", OUT)
