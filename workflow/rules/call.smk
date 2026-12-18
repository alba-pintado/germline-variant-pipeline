rule haplotype_caller:
    """Llamada de variantes por muestra en modo GVCF (permite genotipado conjunto)."""
    input:
        bam="results/bam/{sample}.recal.bam",
        bai="results/bam/{sample}.recal.bai",
        ref=REF, fai=REF + ".fai", dict=REF_DICT,
        dbsnp=config["known_sites"]["dbsnp"],
    output: "results/gvcf/{sample}.g.vcf.gz"
    params: intervals=f"-L {config['intervals']}" if config.get("intervals") else ""
    conda: "../../envs/gatk.yaml"
    log: "logs/haplotype_caller/{sample}.log"
    shell:
        "gatk HaplotypeCaller -R {input.ref} -I {input.bam} -O {output} "
        "-ERC GVCF --dbsnp {input.dbsnp} {params.intervals} 2> {log}"


rule combine_gvcfs:
    input:
        gvcfs=expand("results/gvcf/{sample}.g.vcf.gz", sample=SAMPLES),
        ref=REF,
    output: "results/gvcf/cohort.g.vcf.gz"
    params: args=lambda wc, input: " ".join(f"-V {g}" for g in input.gvcfs)
    conda: "../../envs/gatk.yaml"
    log: "logs/combine_gvcfs.log"
    shell: "gatk CombineGVCFs -R {input.ref} {params.args} -O {output} 2> {log}"


rule genotype_gvcfs:
    """Genotipado conjunto de la cohorte."""
    input:
        gvcf="results/gvcf/cohort.g.vcf.gz",
        ref=REF,
        dbsnp=config["known_sites"]["dbsnp"],
    output: "results/vcf/cohort.raw.vcf.gz"
    conda: "../../envs/gatk.yaml"
    log: "logs/genotype_gvcfs.log"
    shell:
        "gatk GenotypeGVCFs -R {input.ref} -V {input.gvcf} --dbsnp {input.dbsnp} "
        "-O {output} 2> {log}"


rule select_variants:
    """Separa SNPs e indels: cada tipo tiene sus propios umbrales de filtrado."""
    input: vcf="results/vcf/cohort.raw.vcf.gz", ref=REF
    output: temp("results/vcf/cohort.{vartype}.raw.vcf.gz")
    conda: "../../envs/gatk.yaml"
    log: "logs/select_variants/{vartype}.log"
    shell:
        "gatk SelectVariants -R {input.ref} -V {input.vcf} --select-type-to-include {wildcards.vartype} "
        "-O {output} 2> {log}"


rule hard_filter:
    """Filtrado duro (GATK Best Practices) a nivel de sitio y de genotipo."""
    input: vcf="results/vcf/cohort.{vartype}.raw.vcf.gz", ref=REF
    output: temp("results/vcf/cohort.{vartype}.filtered.vcf.gz")
    params:
        filters=lambda wc: config["hard_filters"][wc.vartype.lower()],
        dp=config["min_depth"],
        gq=config["min_gq"],
    conda: "../../envs/gatk.yaml"
    log: "logs/hard_filter/{vartype}.log"
    shell:
        "gatk VariantFiltration -R {input.ref} -V {input.vcf} {params.filters} "
        "--genotype-filter-name lowDP --genotype-filter-expression 'DP < {params.dp}' "
        "--genotype-filter-name lowGQ --genotype-filter-expression 'GQ < {params.gq}' "
        "-O {output} 2> {log}"


rule merge_filtered:
    input: expand("results/vcf/cohort.{vartype}.filtered.vcf.gz", vartype=["SNP", "INDEL"])
    output: "results/vcf/cohort.filtered.vcf.gz"
    params: args=lambda wc, input: " ".join(f"-I {v}" for v in input)
    conda: "../../envs/gatk.yaml"
    log: "logs/merge_filtered.log"
    shell: "gatk MergeVcfs {params.args} -O {output} 2> {log}"


rule normalize:
    """Divide multialélicos y alinea indels a la izquierda (representación canónica)."""
    input: vcf="results/vcf/cohort.filtered.vcf.gz", ref=REF
    output:
        vcf="results/vcf/cohort.filtered.norm.vcf.gz",
        tbi="results/vcf/cohort.filtered.norm.vcf.gz.tbi",
    conda: "../../envs/bcftools.yaml"
    log: "logs/normalize.log"
    shell:
        """
        bcftools norm -m -any -f {input.ref} -Oz -o {output.vcf} {input.vcf} 2> {log}
        tabix -p vcf {output.vcf}
        """


rule pass_only:
    """Conserva solo las variantes que superan todos los filtros de sitio."""
    input: "results/vcf/cohort.filtered.norm.vcf.gz"
    output:
        vcf="results/vcf/cohort.pass.vcf.gz",
        tbi="results/vcf/cohort.pass.vcf.gz.tbi",
    conda: "../../envs/bcftools.yaml"
    shell:
        """
        bcftools view -f PASS -Oz -o {output.vcf} {input}
        tabix -p vcf {output.vcf}
        """
