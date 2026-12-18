rule bwa_index:
    input: REF
    output: multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa")
    conda: "../../envs/align.yaml"
    log: "logs/reference/bwa_index.log"
    shell: "bwa index {input} 2> {log}"


rule faidx:
    input: REF
    output: REF + ".fai"
    conda: "../../envs/align.yaml"
    shell: "samtools faidx {input}"


rule sequence_dict:
    input: REF
    output: REF_DICT
    conda: "../../envs/gatk.yaml"
    log: "logs/reference/sequence_dict.log"
    shell: "gatk CreateSequenceDictionary -R {input} -O {output} 2> {log}"


rule prepare_gtf:
    """VEP en modo GTF necesita el GTF ordenado, comprimido con bgzip e indexado."""
    input: config["vep"]["gtf"]
    output:
        gtf="resources/genome/annotation.sorted.gtf.gz",
        tbi="resources/genome/annotation.sorted.gtf.gz.tbi",
    conda: "../../envs/bcftools.yaml"
    shell:
        """
        awk '!/^#/' {input} | sort -t$'\\t' -k1,1 -k4,4n -k5,5n | bgzip -c > {output.gtf}
        tabix -p gff {output.gtf}
        """
