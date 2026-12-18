#!/usr/bin/env bash
# Descarga un conjunto de datos de prueba pequeño (cromosoma 21, GRCh38)
# procedente de nf-core/test-datasets, para ejecutar el pipeline en minutos.
set -euo pipefail

BASE="https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens"
CHR21="$BASE/genome/chr21"

mkdir -p resources/genome resources/known_sites resources/reads

get() { curl -fsSL "$1" -o "$2"; echo "  ✓ $2"; }

echo "Referencia (chr21) y anotación GENCODE"
get "$CHR21/sequence/genome.fasta"        resources/genome/genome.fasta
get "$CHR21/sequence/chr21_gencode.gtf"   resources/genome/chr21_gencode.gtf

echo "Sitios conocidos (dbSNP, Mills/1000G, gnomAD)"
for f in dbsnp_138.hg38.vcf.gz mills_and_1000G.indels.hg38.vcf.gz gnomAD.r2.1.1.vcf.gz; do
  get "$CHR21/germlineresources/$f"     "resources/known_sites/$f"
  get "$CHR21/germlineresources/$f.tbi" "resources/known_sites/$f.tbi"
done

echo "Lecturas Illumina pareadas (2 muestras)"
for f in test_1 test_2 test2_1 test2_2; do
  get "$BASE/illumina/fastq/$f.fastq.gz" "resources/reads/$f.fastq.gz"
done

echo "Listo. Ejecuta: snakemake -s workflow/Snakefile --use-conda --cores 4"
