# Actividad2: pipeline de control de calidad, mapeo y evaluación de lecturas

Flujo de trabajo en shell para el control de calidad de lecturas Illumina (FASTQ), su alineamiento contra una secuencia de referencia con HISAT2, la conversión a BAM y la evaluación de la calidad del mapeo.

## Tabla de contenidos
- [Requisitos](#requisitos)
- [Instalación del entorno](#instalación-del-entorno)
- [Estructura del proyecto](#estructura-del-proyecto)
- [Flujo de trabajo](#flujo-de-trabajo)
- [Resultados](#resultados)
- [Notas](#notas)
- [Autor](#autor)

## Requisitos
- Linux, macOS o WSL
- [Conda](https://docs.conda.io/) o Miniconda
- Lecturas pareadas `*_R1*.fastq.gz` y `*_R2*.fastq.gz`
- Genoma de referencia `Referencia.fasta`

Herramientas: FastQC, fastp, MultiQC, HISAT2, SAMtools 1.19, Qualimap, BWA, Unicycler, QUAST, Prokka, Bakta, Bandage, HTSlib y OpenJDK 17.

## Instalación del entorno
```bash
conda create -n Actividad2 -c bioconda -c conda-forge -c defaults -c r \
  fastqc fastp multiqc hisat2 bwa samtools=1.19 unicycler htslib openjdk=17 \
  bandage quast qualimap prokka bakta
conda activate Actividad2
```

## Estructura del proyecto
Actividad2/
├── *.fastq.gz # Lecturas de entrada
├── Referencia.fasta # Genoma de referencia
├── muestras.txt # Lista de muestras
├── Quality/
│ ├── Raw/ # Informes FastQC
│ └── Filtered/
├── Trimmed/
├── SAM/ # Alineamientos en SAM
└── BAM/
└── Sorted/
└── Quality/ # Informes Qualimap

text

## Flujo de trabajo

### 1. Control de calidad con FastQC
```bash
mkdir -p Quality/Raw Quality/Filtered Trimmed
fastqc *fastq.gz --outdir Quality/Raw/ -t 32
```
La calidad de las lecturas fue muy buena, por lo que no se aplicó filtrado con fastp.

### 2. Informe resumen con MultiQC
```bash
multiqc .
```

### 3. Lista de muestras
```bash
ls *fastq.gz | cut -d _ -f 1 | sort -u > muestras.txt
```

### 4. Índice de HISAT2
```bash
hisat2-build -p 4 Referencia.fasta Referencia
```
Genera ocho ficheros, de `Referencia.1.ht2` a `Referencia.8.ht2`. El índice se crea una sola vez y se reutiliza para todas las muestras.

### 5. Alineamiento
```bash
mkdir SAM
for i in $(cat muestras.txt); do
  hisat2 -x Referencia -1 $i*R1* -2 $i*R2* -S SAM/$i.sam
done
```

### 6. Conversión a BAM y ordenación
```bash
mkdir -p BAM/Sorted
for i in $(cat muestras.txt); do
  samtools view -Sb SAM/$i.sam --threads 32 -o BAM/$i.bam
done

for i in $(cat muestras.txt); do
  samtools sort BAM/$i*bam -o BAM/Sorted/${i}_sorted.bam
done
```
El formato BAM ocupa menos que SAM, y ordenar las lecturas mejora la eficiencia del análisis posterior.

### 7. Calidad del mapeo con Qualimap
```bash
mkdir BAM/Sorted/Quality
for i in $(cat muestras.txt); do
  qualimap bamqc -bam BAM/Sorted/${i}_sorted.bam -outdir BAM/Sorted/Quality/$i
done
```

### 8. Informe conjunto de todas las muestras
Crea un fichero `MultiR.txt` con una muestra por línea, separando con tabulación el nombre y la ruta completa de su BAM. Después ejecuta:
```bash
cd BAM/Sorted/Quality
qualimap multi-bamqc -d MultiR.txt -r
multiqc /home/monge/Actividad2/BAM/Sorted/Quality -o multiqc_out
```

## Resultados
- `Quality/Raw/`: informes de calidad de las lecturas crudas
- `BAM/Sorted/*_sorted.bam`: alineamientos ordenados
- `BAM/Sorted/Quality/`: informes de Qualimap por muestra
- `multiqc_out/`: informe MultiQC unificado

## Notas
- Ajusta el número de hilos (`-t`, `--threads`, `-p`) a los de tu equipo.
- Cambia la ruta absoluta `/home/monge/...` por la tuya.
- Prokka, Bakta, Unicycler, QUAST, BWA y Bandage están instalados para análisis posteriores (ensamblado y anotación) que no se incluyen en este flujo.

## Autor
Monge, [@tu-usuario](https://github.com/tu-usuario)
