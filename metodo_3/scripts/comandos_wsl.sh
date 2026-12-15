# ==============================================================================
# PIPELINE DE PROCESAMIENTO Y CUANTIFICACIÓN RNA-SEQ EN WSL (UBUNTU)
# Flujo: FastQC + MultiQC -> Trimmomatic (PE) -> FastQC + MultiQC -> Salmon (PE)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CREACIÓN Y ACTIVACIÓN DEL ENTORNO CONDA
# ------------------------------------------------------------------------------
# conda create -n rna_validacion -c bioconda -c conda-forge fastqc multiqc trimmomatic salmon
# conda activate rna_validacion

# ------------------------------------------------------------------------------
# 1. CREACIÓN DE LA ESTRUCTURA DE DIRECTORIOS
# ------------------------------------------------------------------------------
mkdir -p \
    00_inputs/Fastqs \
    01_qc_raw \
    02_trimmomatic/unpaired \
    03_qc_trimmed \
    04_salmon_index \
    05_salmon_quant \
    06_resultados_R \
    07_logs \
    scripts \
    docs

# ------------------------------------------------------------------------------
# 2. CONTROL DE CALIDAD DE LECTURAS CRUDAS (FASTQC + MULTIQC)
# ------------------------------------------------------------------------------
fastqc -t 4 00_inputs/Fastqs/{AbrahamSimpson,HomerSimpson,MaggieSimpson,BartSimpson,LisaSimpson}_{R1,R2}.fastq.gz --outdir 01_qc_raw/
multiqc 01_qc_raw/ -o 01_qc_raw/

# ------------------------------------------------------------------------------
# 3. RECORTE DE ADAPTADORES Y FILTRADO DE CALIDAD (TRIMMOMATIC)
# ------------------------------------------------------------------------------
ADAPTERS=$(find "$CONDA_PREFIX" -name "TruSeq3-PE.fa" | head -n 1)

for sample in AbrahamSimpson BartSimpson HomerSimpson LisaSimpson MaggieSimpson; do
    trimmomatic PE -threads 4 -phred33 \
        "00_inputs/Fastqs/${sample}_R1.fastq.gz" \
        "00_inputs/Fastqs/${sample}_R2.fastq.gz" \
        "02_trimmomatic/${sample}_R1_paired.fastq.gz" \
        "02_trimmomatic/unpaired/${sample}_R1_unpaired.fastq.gz" \
        "02_trimmomatic/${sample}_R2_paired.fastq.gz" \
        "02_trimmomatic/unpaired/${sample}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:"${ADAPTERS}":2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50
done

# ------------------------------------------------------------------------------
# 4. CONTROL DE CALIDAD POST-TRIMMING (FASTQC + MULTIQC)
# ------------------------------------------------------------------------------
fastqc -t 4 02_trimmomatic/*_paired.fastq.gz --outdir 03_qc_trimmed/
multiqc 03_qc_trimmed/ -o 03_qc_trimmed/

# ------------------------------------------------------------------------------
# 5. INDEXADO Y CUANTIFICACIÓN DE TRANSCRITOS (SALMON)
# ------------------------------------------------------------------------------
salmon index \
    -t 00_inputs/Referencia.fasta \
    -i 04_salmon_index \
    -k 31

for sample in AbrahamSimpson BartSimpson HomerSimpson LisaSimpson MaggieSimpson; do
    salmon quant \
        -i 04_salmon_index \
        -l A \
        -1 "02_trimmomatic/${sample}_R1_paired.fastq.gz" \
        -2 "02_trimmomatic/${sample}_R2_paired.fastq.gz" \
        -p 4 \
        -o "05_salmon_quant/${sample}"
done

# Verificación de archivos quant.sf generados
find 05_salmon_quant -name "quant.sf"
