VEP = config["vep"]


def vep_source_inputs(wc):
    if VEP["mode"] == "gtf":
        return {"gtf": "resources/genome/annotation.sorted.gtf.gz"}
    return {}


def vep_source_args(wc, input):
    if VEP["mode"] == "gtf":
        return f"--gtf {input.gtf}"
    return (
        f"--offline --cache --dir_cache {VEP['cache_dir']} --cache_version {VEP['cache_version']} "
        f"--species {VEP['species']} --assembly {VEP['assembly']} "
        "--everything --check_existing"
    )


rule vep:
    """Anotación funcional: gen, transcrito, consecuencia, impacto, HGVS
    y frecuencia alélica poblacional en gnomAD."""
    input:
        unpack(vep_source_inputs),
        vcf="results/vcf/cohort.pass.vcf.gz",
        ref=REF,
        fai=REF + ".fai",
        gnomad=config["gnomad"],
    output:
        vcf="results/annotated/cohort.vep.vcf.gz",
        tbi="results/annotated/cohort.vep.vcf.gz.tbi",
        html="results/annotated/cohort.vep_summary.html",
    params: source=vep_source_args
    threads: THREADS["default"]
    conda: "../../envs/vep.yaml"
    log: "logs/vep.log"
    shell:
        """
        vep --input_file {input.vcf} --output_file {output.vcf} \
            --vcf --compress_output bgzip --force_overwrite \
            --fasta {input.ref} {params.source} \
            --hgvs --symbol --canonical --biotype --variant_class \
            --custom file={input.gnomad},short_name=gnomAD,format=vcf,type=exact,fields=AF \
            --stats_file {output.html} --fork {threads} 2> {log}
        tabix -p vcf {output.vcf}
        """


rule report:
    """Tabla de variantes legible y resumen en Markdown con figuras."""
    input: "results/annotated/cohort.vep.vcf.gz"
    output:
        tsv="results/report/variants.tsv",
        md="results/report/summary.md",
        fig="results/report/variant_summary.png",
    conda: "../../envs/python.yaml"
    script: "../../scripts/summarize_variants.py"
