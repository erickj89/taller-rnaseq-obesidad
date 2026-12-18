# 1. Pipeline de control de calidad, mapeo y evaluación de lecturas

Flujo de trabajo en shell para el control de calidad de lecturas RNAseq (FASTQ), su alineamiento contra una secuencia de referencia con HISAT2, la conversión a BAM y la evaluación de la calidad del mapeo.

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

Herramientas: FastQC, fastp, MultiQC, HISAT2, Qualimap.

## Instalación del entorno

```bash
conda create -n Actividad2 -c bioconda -c conda-forge -c defaults -c r \
  fastqc fastp multiqc hisat2 bwa samtools=1.19 unicycler htslib openjdk=17 \
  bandage quast qualimap prokka bakta
conda activate Actividad2
```

## Estructura del proyecto

```
Actividad2/
├── *.fastq.gz          # Lecturas de entrada
├── Referencia.fasta    # Genoma de referencia
├── muestras.txt        # Lista de muestras
├── Quality/
│   ├── Raw/            # Informes FastQC
│   └── Filtered/
├── Trimmed/
├── SAM/                # Alineamientos en SAM
└── BAM/
    └── Sorted/
        └── Quality/    # Informes Qualimap
```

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
<img width="1565" height="457" alt="image" src="https://github.com/user-attachments/assets/7cb2459c-dc54-44b3-a2a2-c0872cce671d" />

<img width="1561" height="447" alt="image" src="https://github.com/user-attachments/assets/b493483d-3f6f-4b85-a201-84962f1fcc0f" />

<img width="1557" height="572" alt="image" src="https://github.com/user-attachments/assets/601c2e34-d565-4713-afd9-4b54afe79481" />

<img width="1565" height="577" alt="image" src="https://github.com/user-attachments/assets/b6e9d66c-4a57-4829-b913-fb8cd3ba0b4b" />

<img width="1562" height="747" alt="image" src="https://github.com/user-attachments/assets/b9bae236-cdb6-4e51-9652-52c8ff7b603e" />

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

### 6. Conversión a BAM y ordenar alineamientos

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

Crear un fichero `MultiR.txt` con una muestra por línea, separando con tabulación el nombre y la ruta completa de su BAM. Después ejecutar:

```bash
cd BAM/Sorted/Quality
qualimap multi-bamqc -d MultiR.txt -r
multiqc /home/monge/Actividad2/BAM/Sorted/Quality -o multiqc_out
```

<p align="center">
  <img width="887" height="721" alt="Imagen 1" src="https://github.com/user-attachments/assets/4744f3d8-4d21-4ac2-ad0e-fed5cf3d6002" />
</p>

<p align="center">
  <img width="887" height="721" alt="Imagen 2" src="https://github.com/user-attachments/assets/2517290c-689d-488a-85a7-014140f2aa23" />
</p>

<p align="center">
  <img width="886" height="722" alt="Imagen 3" src="https://github.com/user-attachments/assets/2e0abaf8-4d58-4aac-be55-1fdb4dbe22f6" />
</p>

## Resultados

- `Quality/Raw/`: informes de calidad de las lecturas crudas
- `BAM/Sorted/*_sorted.bam`: alineamientos ordenados
- `BAM/Sorted/Quality/`: informes de Qualimap por muestra
- `multiqc_out/`: informe MultiQC unificado

## Notas

- Ajusta el número de hilos (`-t`, `--threads`, `-p`) a los de tu equipo.
- Cambia la ruta absoluta `/home/monge/...` por la tuya.

## Autor

IvanML93, [@IvanML93](https://github.com/IvanML93)


