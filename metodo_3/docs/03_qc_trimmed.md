# 03. Control de calidad post-recorte con FastQC y MultiQC

## Objetivo
Evaluar la calidad de las lecturas pareadas recortadas (`*_R1_paired.fastq.gz` y `*_R2_paired.fastq.gz`) ubicadas en `02_trimmomatic/` tras el paso con Trimmomatic, y generar un informe agregado en `03_qc_trimmed/` para comparar el estado de las muestras respecto al control crudo (`01_qc_raw/`).

## Ejecución en WSL
Se crea el directorio de salida `03_qc_trimmed/`, se ejecuta **FastQC** sobre los 10 archivos FASTQ pareados de las 5 muestras y se consolida el resultado con **MultiQC**:

```bash
mkdir -p 03_qc_trimmed
fastqc 02_trimmomatic/{AbrahamSimpson,HomerSimpson,MaggieSimpson,BartSimpson,LisaSimpson}_{R1,R2}_paired.fastq.gz --outdir 03_qc_trimmed/
multiqc 03_qc_trimmed/ -o 03_qc_trimmed/
```

### Detalle de los comandos
* **`mkdir -p 03_qc_trimmed`:** Crea la carpeta de salida para el control de calidad post-recorte si no existe.
* **`fastqc`:** Analiza cada archivo pareado recortado y genera su informe `.html` y `.zip`.
* **`02_trimmomatic/{AbrahamSimpson,HomerSimpson,MaggieSimpson,BartSimpson,LisaSimpson}_{R1,R2}_paired.fastq.gz`:** Selecciona mediante expansión de llaves en Bash los archivos `R1` y `R2` pareados de las 5 muestras.
* **`--outdir 03_qc_trimmed/`:** Guarda los informes individuales de FastQC en `03_qc_trimmed/`.
* **`multiqc 03_qc_trimmed/ -o 03_qc_trimmed/`:** Agrupa las métricas de las 10 salidas de FastQC en `multiqc_report.html` y `multiqc_data/` dentro de `03_qc_trimmed/`.
