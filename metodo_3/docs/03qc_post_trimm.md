# 3. Control de calidad post-recorte con FastQC y MultiQC

## Objetivo
Evaluar la calidad de las lecturas pareadas recortadas (`*_R1_paired.fastq.gz` y `*_R2_paired.fastq.gz`) ubicadas en `02_trimmomatic/` tras el paso con Trimmomatic, y generar un informe agregado en `03_qc_trimmed/` para comparar el estado de las muestras respecto al control crudo (`01_qc_raw/`).

# Gráficos de control de calidad (MultiQC)

### Calidad por posición (`Per Base Sequence Quality`)
![Calidad por posición](figuras/fastqc_per_base_sequence_quality_plot_post_trimm.png)

### Contenido de adaptadores (`Adapter Content`)
![Contenido de adaptadores](figuras/fastqc_adapter_content_plot_post_trimm.png)

### Niveles de duplicación (`Sequence Duplication Levels`)
![Niveles de duplicación](figuras/fastqc_sequence_duplication_levels_plot_post_trimm.png)

### Contenido GC por secuencia (`Per Sequence GC Content`)
![Contenido GC por secuencia](figuras/fastqc_per_sequence_gc_content_plot_post_trimm.png)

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

### Interpretación de resultados

Tras el filtrado y recorte con Trimmomatic, las 10 bibliotecas pareadas (`R1_paired` y `R2_paired`) conservan una calidad técnica alta, estable y homogénea entre las 5 muestras y entre ambos sentidos de lectura:

* **Calidad por posición y por secuencia:** Las curvas de calidad media se mantienen constantes en torno a Phred ~35–36 desde el inicio hasta el final de las lecturas (~150 pb), íntegramente dentro de la zona verde (> Q30) y con el grueso de las secuencias concentradas en puntuaciones medias de 35–36.
* **Niveles de duplicación:** La tasa de duplicación permanece mínima (0,2 % – 0,8 %), sin alteraciones respecto a los datos de partida.
* **Contenido en GC:** El porcentaje medio de GC se mantiene constante en todas las muestras (45,0 % – 46,0 %), preservando la misma distribución por secuencia (pico principal en ~40–45 % y hombro secundario hacia valores más altos) y la total superposición entre curvas, lo que confirma que el recorte no ha introducido sesgos de composición.
* **Contenido de adaptadores:** La señal residual de adaptadores es prácticamente nula (< 1 % en la mayoría de muestras y < 1,7 % en el punto máximo hacia los 140 pb), quedando por debajo de cualquier umbral crítico. *(Nota: MultiQC reporta `0.0M` en el recuento de lecturas por redondeo de escala al tratarse de un conjunto de datos reducido).*

### Conclusión del paso

Las lecturas pareadas filtradas (`_paired`) superan el control de calidad post-procesado sin degradación de señal ni sesgos técnicos, quedando listas para proceder con la cuantificación de transcritos mediante Salmon.
