# 1. Control de calidad con los datos crudos

## Objetivo
Evaluar la calidad técnica de las lecturas crudas con **FastQC** y **MultiQC** para detectar adaptadores y regiones de baja calidad.

## Gráficos de control de calidad (MultiQC)

### Calidad por posición (`Per Base Sequence Quality`)
![Calidad por posición](figuras/fastqc_per_base_sequence_quality_plot.png)

### Contenido de adaptadores (`Adapter Content`)
![Contenido de adaptadores](figuras/fastqc_adapter_content_plot.png)

### Niveles de duplicación (`Sequence Duplication Levels`)
![Niveles de duplicación](figuras/fastqc_sequence_duplication_levels_plot.png)

### Contenido GC por secuencia (`Per Sequence GC Content`)
![Contenido GC por secuencia](figuras/fastqc_per_sequence_gc_content_plot.png)

---
## Ejecución del control de calidad crudo

Se evalúa la calidad de los archivos FASTQ originales en `00_inputs/Fastqs/` mediante **FastQC** y se agregan todos los resultados en un informe conjunto con **MultiQC**:

```bash
fastqc 00_inputs/Fastqs/{AbrahamSimpson,HomerSimpson,MaggieSimpson,BartSimpson,LisaSimpson}_{R1,R2}.fastq.gz --outdir 01_qc_raw/
multiqc 01_qc_raw/ -o 01_qc_raw/
```
## Interpretación de resultados

En conjunto, las 5 muestras presentan un perfil técnico **muy limpio, estable y homogéneo** entre individuos y entre lecturas *forward* (`R1`) y *reverse* (`R2`):

- **Calidad por posición:** Las curvas de las 10 bibliotecas se mantienen estables en torno a **Phred ~35–36** a lo largo de toda la longitud de lectura (~150 pb), íntegramente dentro de la zona verde (`> Q30`), sin caídas acusadas en los extremos.
- **Niveles de duplicación:** La tasa de duplicación es mínima (**0,2 % – 0,8 %**), concentrándose prácticamente el **100 %** de las secuencias en nivel de duplicación `1`. No se observa sobreduplicación artificial en las librerías crudas.
- **Contenido en GC:** El porcentaje medio de GC es prácticamente idéntico en todas las muestras (**45,0 % – 46,0 %**). La distribución por secuencia muestra un pico principal alrededor del **40–45 %** y un hombro secundario hacia valores más altos (~55–70 %), comportamiento esperable al trabajar sobre un panel acotado de genes/transcritos frente a un transcriptoma completo. La superposición entre las 10 curvas confirma consistencia técnica entre muestras.
- **Contenido de adaptadores:** La presencia de adaptadores es baja (**< 2 %** en todas las muestras, con la mayoría por debajo del **1 %**), observándose un ligero repunte hacia el extremo 3' (~120–140 pb) debido a fragmentos ligeramente más cortos que la longitud de lectura.

---

## Conclusión del paso

Los datos de partida poseen una calidad óptima para continuar el flujo. El ligero incremento de adaptadores hacia el final de las lecturas justifica aplicar un recorte de adaptadores y control de calidad de extremos con **Trimmomatic** (`02_trimmomatic/`) antes de proceder con la cuantificación mediante **Salmon**.
