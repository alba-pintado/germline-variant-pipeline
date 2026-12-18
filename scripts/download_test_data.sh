#!/usr/bin/env bash
# Downloads a small test dataset (chromosome 21, GRCh38) from
# nf-core/test-datasets so the pipeline runs in a few minutes.
set -euo pipefail

BASE="https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens"
CHR21="$BASE/genome/chr21"

mkdir -p resources/genome resources/known_sites resources/reads

get() { curl -fsSL "$1" -o "$2"; echo "  ✓ $2"; }

echo "Reference (chr21) and GENCODE annotation"
get "$CHR21/sequence/genome.fasta"        resources/genome/genome.fasta
get "$CHR21/sequence/chr21_gencode.gtf"   resources/genome/chr21_gencode.gtf

echo "Known sites (dbSNP, Mills/1000G, gnomAD)"
for f in dbsnp_138.hg38.vcf.gz mills_and_1000G.indels.hg38.vcf.gz gnomAD.r2.1.1.vcf.gz; do
  get "$CHR21/germlineresources/$f"     "resources/known_sites/$f"
  get "$CHR21/germlineresources/$f.tbi" "resources/known_sites/$f.tbi"
done

echo "Paired-end Illumina reads (2 samples)"
for f in test_1 test_2 test2_1 test2_2; do
  get "$BASE/illumina/fastq/$f.fastq.gz" "resources/reads/$f.fastq.gz"
done

echo "Done. Run: snakemake -s workflow/Snakefile --use-conda --cores 4"
