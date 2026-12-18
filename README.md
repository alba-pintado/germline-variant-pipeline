# Germline Variant Pipeline 🧬

Pipeline reproducible en **Snakemake** para detectar y anotar **variantes germinales (SNVs e indels)** a partir de secuenciación Illumina pareada (paneles, WES o WGS), siguiendo las **GATK Best Practices**.

Va de los FASTQ crudos a una tabla de variantes anotada y lista para interpretar, con control de calidad en cada etapa.

```mermaid
flowchart TD
    A[/"<b>FASTQ pareados</b><br/>Illumina"/]:::io --> B["<b>1. Control de calidad</b><br/>FastQC"]:::qc
    B --> C["<b>2. Alineamiento</b><br/>BWA-MEM + samtools sort"]:::step
    C --> D["<b>3. Marcado de duplicados</b><br/>GATK MarkDuplicates"]:::step
    D --> E["<b>4. Recalibración (BQSR)</b><br/>BaseRecalibrator + ApplyBQSR"]:::step
    R1[("dbSNP · Mills/1000G")]:::db -.-> E
    E --> F["<b>5. Llamada de variantes</b><br/>HaplotypeCaller -ERC GVCF"]:::step
    F --> G["<b>6. Genotipado conjunto</b><br/>CombineGVCFs + GenotypeGVCFs"]:::step
    G --> H["<b>7. Filtrado duro</b><br/>SNPs e indels por separado · DP/GQ"]:::step
    H --> I["<b>8. Normalización</b><br/>bcftools norm"]:::step
    I --> J["<b>9. Anotación</b><br/>Ensembl VEP"]:::step
    R2[("GENCODE · gnomAD")]:::db -.-> J
    J --> K[/"<b>10. Informe</b><br/>variants.tsv · summary.md · figuras"/]:::io
    E --> Q["<b>MultiQC</b><br/>informe de QC unificado"]:::qc
    B --> Q
    I --> Q
    J --> Q

    classDef io fill:#7B1E3A,stroke:#7B1E3A,color:#ffffff
    classDef step fill:#D6187A,stroke:#7B1E3A,color:#ffffff
    classDef qc fill:#F4A6C1,stroke:#D6187A,color:#4a0f22
    classDef db fill:#ffffff,stroke:#D6187A,color:#7B1E3A
```

## Etapas

| # | Etapa | Herramienta | Por qué |
|---|---|---|---|
| 1 | Control de calidad de lecturas | FastQC | Detectar baja calidad, adaptadores o sesgos antes de alinear |
| 2 | Alineamiento y ordenación | BWA-MEM, samtools | Mapear las lecturas a GRCh38 con *read groups* |
| 3 | Marcado de duplicados | GATK MarkDuplicates | Evitar que los duplicados de PCR inflen el soporte de una variante |
| 4 | Recalibración de calidades (BQSR) | GATK BaseRecalibrator / ApplyBQSR | Corregir errores sistemáticos del secuenciador usando dbSNP y Mills |
| 5 | Llamada de variantes | GATK HaplotypeCaller (`-ERC GVCF`) | Reensamblado local por muestra; el GVCF permite añadir muestras sin recalcular |
| 6 | Genotipado conjunto | GATK CombineGVCFs + GenotypeGVCFs | Genotipar toda la cohorte a la vez |
| 7 | Filtrado duro | GATK VariantFiltration | Umbrales distintos para SNPs e indels (QD, FS, MQ, SOR…) y filtros por genotipo (DP, GQ) |
| 8 | Normalización | bcftools norm | Separar multialélicos y alinear indels a la izquierda |
| 9 | Anotación | Ensembl VEP | Gen, transcrito canónico, consecuencia, impacto, HGVS c./p. y frecuencia en gnomAD |
| 10 | Informe | Python (pandas, matplotlib), MultiQC | Tabla legible, resumen con Ti/Tv y variantes raras de impacto alto o moderado |

## Estructura

```
├── config/
│   ├── config.yaml          # rutas, filtros y parámetros
│   └── samples.tsv          # una fila por muestra
├── envs/                    # un entorno conda por herramienta (versiones fijadas)
├── workflow/
│   ├── Snakefile
│   └── rules/               # reference · qc · align · call · annotate
├── scripts/
│   ├── download_test_data.sh
│   └── summarize_variants.py
└── docs/example_output/     # resultado de ejemplo con los datos de prueba
```

## Uso rápido

```bash
# 1. Entorno con Snakemake
mamba create -n snakemake -c conda-forge -c bioconda snakemake
mamba activate snakemake

# 2. Datos de prueba (cromosoma 21, ~100 MB)
bash scripts/download_test_data.sh

# 3. Ejecutar (cada regla instala su propio entorno conda)
snakemake -s workflow/Snakefile --use-conda --cores 4
```

Resultados principales:

| Archivo | Contenido |
|---|---|
| `results/annotated/cohort.vep.vcf.gz` | VCF final anotado |
| `results/report/variants.tsv` | Una fila por variante y muestra, con gen, consecuencia, HGVS, gnomAD AF, DP y GQ |
| `results/report/summary.md` | Resumen y variantes raras con impacto alto o moderado |
| `results/qc/multiqc_report.html` | Informe de QC de todas las etapas |

## Usar datos propios

1. Añadir las muestras a `config/samples.tsv` (`sample`, `fq1`, `fq2`, `platform`, `library`).
2. En `config/config.yaml`, apuntar a la referencia GRCh38 completa y a los recursos de GATK.
3. Para la anotación, cambiar `vep.mode` a `offline` e indicar una caché de Ensembl (`vep_install`).
4. Para paneles o exomas, indicar el BED de captura en `intervals`.

## Resultado de ejemplo

Con los datos de prueba (2 muestras, cromosoma 21) el pipeline se ejecuta en pocos minutos con 2 CPUs:

- 100 % de lecturas mapeadas y < 0,1 % de duplicados.
- 106 sitios variantes que superan los filtros; tras pasar a una fila por muestra quedan 156 genotipos (152 SNVs y 4 indels).
- 10 variantes *missense* en genes como *NRIP1*, *USP25*, *MRPL39* y *ADAMTS5*.

![Resumen de variantes](docs/example_output/variant_summary.png)

> **Nota sobre los datos de prueba.** Las lecturas de nf-core/test-datasets son **simuladas** con mutaciones introducidas al azar. Por eso el ratio Ti/Tv (≈ 0,3) y el porcentaje de variantes en dbSNP son muy inferiores a los de un genoma real (Ti/Tv ≈ 2,0–2,1 en WGS, y > 90 % en dbSNP). Sirven para comprobar que el pipeline funciona de principio a fin, no para extraer conclusiones biológicas.

## Próximos pasos

- [ ] Anotación con ClinVar y COSMIC (`bcftools annotate`) y clasificación según ACMG.
- [ ] Llamada de variantes somáticas (GATK Mutect2) para pares tumor-normal.
- [ ] Validación frente a la verdad de referencia de GIAB (NA12878) con `hap.py` (precisión y sensibilidad).
- [ ] Cobertura por gen y exón (mosdepth) para paneles diagnósticos.
- [ ] Contenedores (Docker/Singularity) e integración continua con GitHub Actions.

## Autora

**Alba Pintado Rodrigo** · Bioinformática y bioestadística
[LinkedIn](https://linkedin.com/in/albapintado) · alba.pintado.rodrigo@gmail.com

Datos de prueba: [nf-core/test-datasets](https://github.com/nf-core/test-datasets) (licencia MIT).
