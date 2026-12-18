rule bwa_mem:
    """Alineamiento al genoma de referencia y ordenación por coordenada."""
    input:
        r1=lambda wc: fastq(wc, "fq1"),
        r2=lambda wc: fastq(wc, "fq2"),
        idx=multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    output: temp("results/bam/{sample}.sorted.bam")
    params: rg=read_group
    threads: THREADS["bwa"]
    conda: "../../envs/align.yaml"
    log: "logs/bwa_mem/{sample}.log"
    shell:
        """
        bwa mem -t {threads} -R '{params.rg}' {REF} {input.r1} {input.r2} 2> {log} \
            | samtools sort -@ {threads} -o {output} - 2>> {log}
        """


rule mark_duplicates:
    """Marca duplicados de PCR/ópticos para que no inflen el soporte de variantes."""
    input: "results/bam/{sample}.sorted.bam"
    output:
        bam=temp("results/bam/{sample}.dedup.bam"),
        metrics="results/qc/picard/{sample}.dup_metrics.txt",
    conda: "../../envs/gatk.yaml"
    log: "logs/mark_duplicates/{sample}.log"
    shell:
        "gatk MarkDuplicates -I {input} -O {output.bam} -M {output.metrics} "
        "--CREATE_INDEX false 2> {log}"


rule base_recalibrator:
    """Modela los errores sistemáticos de calidad de base usando sitios conocidos."""
    input:
        bam="results/bam/{sample}.dedup.bam",
        ref=REF, fai=REF + ".fai", dict=REF_DICT,
        dbsnp=config["known_sites"]["dbsnp"],
        mills=config["known_sites"]["mills"],
    output: "results/bam/{sample}.recal_table.txt"
    conda: "../../envs/gatk.yaml"
    log: "logs/bqsr/{sample}.recalibrator.log"
    shell:
        "gatk BaseRecalibrator -I {input.bam} -R {input.ref} "
        "--known-sites {input.dbsnp} --known-sites {input.mills} "
        "-O {output} 2> {log}"


rule apply_bqsr:
    input:
        bam="results/bam/{sample}.dedup.bam",
        table="results/bam/{sample}.recal_table.txt",
        ref=REF,
    output:
        bam="results/bam/{sample}.recal.bam",
        bai="results/bam/{sample}.recal.bai",
    conda: "../../envs/gatk.yaml"
    log: "logs/bqsr/{sample}.apply.log"
    shell:
        "gatk ApplyBQSR -I {input.bam} -R {input.ref} --bqsr-recal-file {input.table} "
        "-O {output.bam} --create-output-bam-index true 2> {log}"
