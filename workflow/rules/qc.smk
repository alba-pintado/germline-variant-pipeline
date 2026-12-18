rule fastqc:
    """Control de calidad de las lecturas crudas."""
    input: lambda wc: fastq(wc, "fq1" if wc.read == "R1" else "fq2")
    output:
        html="results/qc/fastqc/{sample}_{read}_fastqc.html",
        zip="results/qc/fastqc/{sample}_{read}_fastqc.zip",
    params: outdir="results/qc/fastqc/tmp_{sample}_{read}"
    conda: "../../envs/qc.yaml"
    log: "logs/fastqc/{sample}_{read}.log"
    shell:
        """
        mkdir -p {params.outdir}
        fastqc --quiet -o {params.outdir} {input} 2> {log}
        mv {params.outdir}/*_fastqc.html {output.html}
        mv {params.outdir}/*_fastqc.zip {output.zip}
        rm -r {params.outdir}
        """


rule bam_stats:
    """Métricas de alineamiento: tasa de mapeo, pares correctos, cobertura."""
    input: "results/bam/{sample}.recal.bam"
    output:
        flagstat="results/qc/samtools/{sample}.flagstat.txt",
        stats="results/qc/samtools/{sample}.stats.txt",
    conda: "../../envs/qc.yaml"
    shell:
        """
        samtools flagstat {input} > {output.flagstat}
        samtools stats {input} > {output.stats}
        """


rule vcf_stats:
    input: "results/vcf/cohort.filtered.norm.vcf.gz"
    output: "results/qc/bcftools/cohort.stats.txt"
    conda: "../../envs/qc.yaml"
    shell: "bcftools stats -s - {input} > {output}"


rule multiqc:
    """Informe de QC unificado de todas las etapas."""
    input:
        expand("results/qc/fastqc/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=["R1", "R2"]),
        expand("results/qc/samtools/{sample}.{ext}", sample=SAMPLES, ext=["flagstat.txt", "stats.txt"]),
        expand("results/qc/picard/{sample}.dup_metrics.txt", sample=SAMPLES),
        "results/qc/bcftools/cohort.stats.txt",
        "results/annotated/cohort.vep_summary.html",
    output: "results/qc/multiqc_report.html"
    conda: "../../envs/qc.yaml"
    log: "logs/multiqc.log"
    shell:
        "multiqc --force --quiet -o results/qc -n multiqc_report.html "
        "results/qc results/annotated 2> {log}"
