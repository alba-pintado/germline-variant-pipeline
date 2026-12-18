# Germline Variant Pipeline 🧬

A reproducible **Snakemake** pipeline that calls and annotates **germline variants (SNVs and indels)** from paired-end Illumina sequencing (gene panels, WES or WGS), following the **GATK Best Practices**.

It takes raw FASTQ files to an annotated, interpretation-ready variant table, with quality control at every step.

```mermaid
flowchart TD
    A[/"<b>Paired-end FASTQ</b><br/>Illumina"/]:::io --> B["<b>1. Read QC</b><br/>FastQC"]:::qc
    B --> C["<b>2. Alignment</b><br/>BWA-MEM + samtools sort"]:::step
    C --> D["<b>3. Duplicate marking</b><br/>GATK MarkDuplicates"]:::step
    D --> E["<b>4. Base recalibration (BQSR)</b><br/>BaseRecalibrator + ApplyBQSR"]:::step
    R1[("dbSNP · Mills/1000G")]:::db -.-> E
    E --> F["<b>5. Variant calling</b><br/>HaplotypeCaller -ERC GVCF"]:::step
    F --> G["<b>6. Joint genotyping</b><br/>CombineGVCFs + GenotypeGVCFs"]:::step
    G --> H["<b>7. Hard filtering</b><br/>SNPs and indels separately · DP/GQ"]:::step
    H --> I["<b>8. Normalisation</b><br/>bcftools norm"]:::step
    I --> J["<b>9. Annotation</b><br/>Ensembl VEP"]:::step
    R2[("GENCODE · gnomAD")]:::db -.-> J
    J --> K[/"<b>10. Report</b><br/>variants.tsv · summary.md · figures"/]:::io
    E --> Q["<b>MultiQC</b><br/>unified QC report"]:::qc
    B --> Q
    I --> Q
    J --> Q

    classDef io fill:#7B1E3A,stroke:#7B1E3A,color:#ffffff
    classDef step fill:#D6187A,stroke:#7B1E3A,color:#ffffff
    classDef qc fill:#F4A6C1,stroke:#D6187A,color:#4a0f22
    classDef db fill:#ffffff,stroke:#D6187A,color:#7B1E3A
```

## Steps

| # | Step | Tool | Why |
|---|---|---|---|
| 1 | Read quality control | FastQC | Catch low quality, adapters or biases before alignment |
| 2 | Alignment and sorting | BWA-MEM, samtools | Map reads to GRCh38 with proper read groups |
| 3 | Duplicate marking | GATK MarkDuplicates | Keep PCR duplicates from inflating variant support |
| 4 | Base quality recalibration (BQSR) | GATK BaseRecalibrator / ApplyBQSR | Correct systematic sequencer errors using dbSNP and Mills |
| 5 | Variant calling | GATK HaplotypeCaller (`-ERC GVCF`) | Local re-assembly per sample; GVCFs let new samples be added without re-calling |
| 6 | Joint genotyping | GATK CombineGVCFs + GenotypeGVCFs | Genotype the whole cohort together |
| 7 | Hard filtering | GATK VariantFiltration | Separate thresholds for SNPs and indels (QD, FS, MQ, SOR…) plus genotype filters (DP, GQ) |
| 8 | Normalisation | bcftools norm | Split multiallelic sites and left-align indels |
| 9 | Annotation | Ensembl VEP | Gene, canonical transcript, consequence, impact, HGVS c./p. and gnomAD frequency |
| 10 | Report | Python (pandas, matplotlib), MultiQC | Readable table, summary with Ti/Tv and rare high/moderate-impact variants |

## Repository layout

```
├── config/
│   ├── config.yaml          # paths, filters and parameters
│   └── samples.tsv          # one row per sample
├── envs/                    # one conda environment per tool (pinned versions)
├── workflow/
│   ├── Snakefile
│   └── rules/               # reference · qc · align · call · annotate
├── scripts/
│   ├── download_test_data.sh
│   └── summarize_variants.py
└── docs/example_output/     # example output on the test data
```

## Quick start

```bash
# 1. Environment with Snakemake
mamba create -n snakemake -c conda-forge -c bioconda snakemake
mamba activate snakemake

# 2. Test data (chromosome 21, ~100 MB)
bash scripts/download_test_data.sh

# 3. Run (each rule builds its own conda environment)
snakemake -s workflow/Snakefile --use-conda --cores 4
```

Main outputs:

| File | Contents |
|---|---|
| `results/annotated/cohort.vep.vcf.gz` | Final annotated VCF |
| `results/report/variants.tsv` | One row per variant and sample, with gene, consequence, HGVS, gnomAD AF, DP and GQ |
| `results/report/summary.md` | Summary and rare variants with high or moderate impact |
| `results/qc/multiqc_report.html` | QC report across all steps |

## Running on your own data

1. Add your samples to `config/samples.tsv` (`sample`, `fq1`, `fq2`, `platform`, `library`).
2. In `config/config.yaml`, point to the full GRCh38 reference and the GATK resource bundle.
3. For annotation, set `vep.mode` to `offline` and provide an Ensembl cache (`vep_install`).
4. For panels or exomes, set `intervals` to the capture BED file.

## Example output

On the test data (2 samples, chromosome 21) the pipeline runs in a few minutes on 2 CPUs:

- 100% of reads mapped and < 0.1% duplicates.
- 106 variant sites pass the filters, giving 156 sample-level calls (152 SNVs and 4 indels).
- 10 missense variants in genes such as *NRIP1*, *USP25*, *MRPL39* and *ADAMTS5*.

![Variant summary](docs/example_output/variant_summary.png)

> **About the test data.** The nf-core/test-datasets reads are **simulated** with randomly introduced mutations. That is why the Ti/Tv ratio (≈ 0.3) and the share of variants in dbSNP are far lower than in a real genome (Ti/Tv ≈ 2.0–2.1 for WGS, and > 90% in dbSNP). They show that the pipeline works end to end, not anything biological.

## Next steps

- [ ] ClinVar and COSMIC annotation (`bcftools annotate`) and ACMG classification.
- [ ] Somatic variant calling (GATK Mutect2) for tumour–normal pairs.
- [ ] Benchmarking against the GIAB truth set (NA12878) with `hap.py` (precision and recall).
- [ ] Per-gene and per-exon coverage (mosdepth) for diagnostic panels.
- [ ] Containers (Docker/Singularity) and continuous integration with GitHub Actions.

## References

**Workflow and quality control**

1. Mölder F, Jablonski KP, Letcher B, *et al.* Sustainable data analysis with Snakemake. *F1000Research* 2021;10:33. [doi:10.12688/f1000research.29032.3](https://doi.org/10.12688/f1000research.29032.3)
2. Andrews S. FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics, 2010. [bioinformatics.babraham.ac.uk/projects/fastqc](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
3. Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 2016;32(19):3047–3048. [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354)

**Alignment and file handling**

4. Li H, Durbin R. Fast and accurate short read alignment with Burrows–Wheeler transform. *Bioinformatics* 2009;25(14):1754–1760. [doi:10.1093/bioinformatics/btp324](https://doi.org/10.1093/bioinformatics/btp324)
5. Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv* 2013;1303.3997. [arxiv.org/abs/1303.3997](https://arxiv.org/abs/1303.3997)
6. Danecek P, Bonfield JK, Liddle J, *et al.* Twelve years of SAMtools and BCFtools. *GigaScience* 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)

**Variant calling (GATK)**

7. McKenna A, Hanna M, Banks E, *et al.* The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Research* 2010;20(9):1297–1303. [doi:10.1101/gr.107524.110](https://doi.org/10.1101/gr.107524.110)
8. DePristo MA, Banks E, Poplin R, *et al.* A framework for variation discovery and genotyping using next-generation DNA sequencing data. *Nature Genetics* 2011;43(5):491–498. [doi:10.1038/ng.806](https://doi.org/10.1038/ng.806)
9. Van der Auwera GA, Carneiro MO, Hartl C, *et al.* From FastQ data to high-confidence variant calls: the Genome Analysis Toolkit best practices pipeline. *Current Protocols in Bioinformatics* 2013;43:11.10.1–11.10.33. [doi:10.1002/0471250953.bi1110s43](https://doi.org/10.1002/0471250953.bi1110s43)
10. Poplin R, Ruano-Rubio V, DePristo MA, *et al.* Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv* 2018. [doi:10.1101/201178](https://doi.org/10.1101/201178)
11. Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. *Bioinformatics* 2015;31(13):2202–2204. [doi:10.1093/bioinformatics/btv112](https://doi.org/10.1093/bioinformatics/btv112)

**Annotation and reference resources**

12. McLaren W, Gil L, Hunt SE, *et al.* The Ensembl Variant Effect Predictor. *Genome Biology* 2016;17:122. [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
13. Frankish A, Diekhans M, Jungreis I, *et al.* GENCODE 2021. *Nucleic Acids Research* 2021;49(D1):D916–D923. [doi:10.1093/nar/gkaa1087](https://doi.org/10.1093/nar/gkaa1087)
14. Karczewski KJ, Francioli LC, Tiao G, *et al.* The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature* 2020;581:434–443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7)
15. Sherry ST, Ward MH, Kholodov M, *et al.* dbSNP: the NCBI database of genetic variation. *Nucleic Acids Research* 2001;29(1):308–311. [doi:10.1093/nar/29.1.308](https://doi.org/10.1093/nar/29.1.308)
16. Mills RE, Pittard WS, Mullaney JM, *et al.* Natural genetic variation caused by small insertions and deletions in the human genome. *Genome Research* 2011;21(6):830–839. [doi:10.1101/gr.115907.110](https://doi.org/10.1101/gr.115907.110)

## Author

**Alba Pintado Rodrigo** · Bioinformatics and biostatistics
[LinkedIn](https://linkedin.com/in/albapintado) · alba.pintado.rodrigo@gmail.com

Test data: [nf-core/test-datasets](https://github.com/nf-core/test-datasets) (MIT licence).
