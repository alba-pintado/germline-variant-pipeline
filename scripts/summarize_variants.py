"""
Turns the VEP-annotated VCF into a readable table (one row per variant and
sample) and writes a Markdown summary with a figure.

Runs from Snakemake (`snakemake` object) or from the command line:
    python scripts/summarize_variants.py in.vep.vcf.gz out.tsv out.md out.png
"""
import gzip
import sys
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Style: Apple's SF Pro if installed, otherwise Inter (a close open-source match); large text, bold titles
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["SF Pro Display", "Inter", "Helvetica Neue", "Arial", "DejaVu Sans"],
    "font.size": 14,
    "axes.titlesize": 18,
    "axes.titleweight": "bold",
    "axes.labelsize": 15,
    "axes.labelweight": "bold",
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 13,
})

# Palette: pink, fuchsia and garnet
PINK, FUCHSIA, GARNET = "#F4A6C1", "#D6187A", "#7B1E3A"

IMPACT_ORDER = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def parse_vcf(path):
    csq_fields, samples, rows = None, [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = line.split("Format: ")[1].split('"')[0].split("|")
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt, qual, filt, info = f[:8]
            info_d = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in info.split(";"))
            csq = pick_consequence(info_d.get("CSQ", ""), csq_fields)
            fmt_keys = f[8].split(":")
            for sample, sval in zip(samples, f[9:]):
                g = dict(zip(fmt_keys, sval.split(":")))
                gt = g.get("GT", "./.")
                if gt.replace("|", "/") in ("./.", "0/0", "."):
                    continue  # sample does not carry the variant
                rows.append({
                    "sample": sample, "chrom": chrom, "pos": int(pos), "id": vid,
                    "ref": ref, "alt": alt, "qual": float(qual) if qual != "." else None,
                    "type": "SNV" if len(ref) == len(alt) == 1 else "INDEL",
                    "genotype": "HET" if len(set(gt.replace("|", "/").split("/"))) > 1 else "HOM_ALT",
                    "gt": gt, "depth": to_int(g.get("DP")), "gq": to_int(g.get("GQ")),
                    "genotype_filter": g.get("FT", "PASS") or "PASS",
                    "gene": csq.get("SYMBOL", ""), "consequence": csq.get("Consequence", ""),
                    "impact": csq.get("IMPACT", ""), "hgvsc": csq.get("HGVSc", ""),
                    "hgvsp": csq.get("HGVSp", ""), "biotype": csq.get("BIOTYPE", ""),
                    "gnomad_af": to_float(csq.get("gnomAD_AF")),
                })
    return pd.DataFrame(rows)


def pick_consequence(raw, fields):
    """Pick the canonical transcript; otherwise the most severe consequence."""
    if not raw or not fields:
        return {}
    entries = [dict(zip(fields, c.split("|"))) for c in raw.split(",")]
    canonical = [e for e in entries if e.get("CANONICAL") == "YES"]
    pool = canonical or entries
    return min(pool, key=lambda e: IMPACT_ORDER.index(e["IMPACT"]) if e.get("IMPACT") in IMPACT_ORDER else 9)


def to_int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def to_float(x):
    try:
        return float(x.split("&")[0])
    except (AttributeError, ValueError):
        return None


def titv(df):
    snv = df[df["type"] == "SNV"]
    ti = sum((r, a) in TRANSITIONS for r, a in zip(snv["ref"], snv["alt"]))
    tv = len(snv) - ti
    return ti / tv if tv else float("nan")


def make_figure(df, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.6), layout="constrained", gridspec_kw={"width_ratios": [1, 1.3, 1]})
    df.groupby(["type", "genotype"]).size().unstack(fill_value=0).plot.bar(ax=axes[0], rot=0, color=[FUCHSIA, GARNET])
    axes[0].set(title="Variant type and genotype", xlabel="", ylabel="Number of variants")
    axes[0].legend(title="")
    cons = Counter(c for s in df["consequence"] for c in s.split("&") if c)
    pd.Series(cons).sort_values().tail(8).plot.barh(ax=axes[1], color=FUCHSIA)
    axes[1].set(title="Top consequences (VEP)", xlabel="Number of variants")
    axes[2].hist(df["depth"].dropna(), bins=30, color=PINK, edgecolor=GARNET)
    axes[2].set(title="Read depth per variant", xlabel="DP (reads)", ylabel="Number of variants")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(out_png, dpi=150)


def write_summary(df, out_md, png_name):
    known = df["id"].ne(".").mean() * 100 if len(df) else 0
    rare = df[(df["gnomad_af"].isna()) | (df["gnomad_af"] < 0.01)]
    relevant = rare[rare["impact"].isin(["HIGH", "MODERATE"])]
    impact = df["impact"].value_counts().reindex(IMPACT_ORDER, fill_value=0)
    lines = [
        "# Germline variant summary", "",
        f"- Samples: {', '.join(sorted(df['sample'].unique()))}",
        f"- Sample-level variant calls passing site filters: **{len(df)}** "
        f"({(df['type'] == 'SNV').sum()} SNVs, {(df['type'] == 'INDEL').sum()} indels)",
        f"- Heterozygous / homozygous alternate: {(df['genotype'] == 'HET').sum()} / {(df['genotype'] == 'HOM_ALT').sum()}",
        f"- Transition/transversion ratio (Ti/Tv): **{titv(df):.2f}**",
        f"- Present in dbSNP: {known:.1f} %",
        f"- Genotypes flagged as low quality (DP or GQ): {(df['genotype_filter'] != 'PASS').sum()}",
        "", "## Predicted impact (VEP)", "", "| Impact | Count |", "|---|---|",
        *[f"| {k} | {v} |" for k, v in impact.items()],
        "", "## Rare variants (gnomAD AF < 1%) with high or moderate impact", "",
    ]
    if relevant.empty:
        lines.append("None in this region.")
    else:
        lines += ["| Sample | Gene | Variant | Consequence | HGVSp | gnomAD AF | Genotype |", "|---|---|---|---|---|---|---|"]
        for _, r in relevant.iterrows():
            af = "absent" if pd.isna(r["gnomad_af"]) else f"{r['gnomad_af']:.2e}"
            lines.append(f"| {r['sample']} | {r['gene']} | {r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} | "
                         f"{r['consequence']} | {r['hgvsp']} | {af} | {r['genotype']} |")
    lines += ["", f"![Summary]({png_name})", ""]
    with open(out_md, "w") as fh:
        fh.write("\n".join(lines))


def main(vcf, tsv, md, png):
    df = parse_vcf(vcf)
    df.to_csv(tsv, sep="\t", index=False)
    make_figure(df, png)
    write_summary(df, md, png.rsplit("/", 1)[-1])


if __name__ == "__main__":
    if "snakemake" in globals():
        main(snakemake.input[0], snakemake.output.tsv, snakemake.output.md, snakemake.output.fig)
    else:
        main(*sys.argv[1:5])
