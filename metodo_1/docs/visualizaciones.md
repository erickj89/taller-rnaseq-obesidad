> **Figuras del análisis inicial:** representan el resultado de 3 genes obtenido antes de corregir las parejas FASTQ. Las figuras corregidas están en [reanalisis_fastq_corregidos.md](reanalisis_fastq_corregidos.md).

# Visualización de resultados RNA-seq

## Comparación
Obeso 1 (Abraham y Homer) vs. Normopeso (Bart, Lisa y Maggie).

## Volcano plot
![Volcano plot](figuras/volcano_obeso1_normopeso.png)

Representa el cambio de expresión (log2FC) y la
significación estadística (-log10 del padj).

Se identificaron tres genes significativos (padj < 0.05):
- LEPR: sobreexpresado en Obeso 1.
- LEP: infraexpresado en Obeso 1.
- NTRK2: infraexpresado en Obeso 1.

## Heatmap
![Heatmap](figuras/heatmap_obeso1_normopeso.png)

Representa los patrones de expresión de los tres genes
significativos en las cinco muestras.

Se utilizaron recuentos normalizados por DESeq2,
transformados con log2(x + 1) y estandarizados por gen.

## Tabla de expresión génica

Recuentos normalizados por DESeq2.

| Gen | Abraham | Homer | Bart | Lisa | Maggie |
|---|---:|---:|---:|---:|---:|
| LEP | 14.89 | 29.09 | 69.07 | 71.11 | 67.13 |
| LEPR | 104.51 | 58.87 | 6.70 | 20.08 | 20.36 |
| NTRK2 | 5.24 | 9.67 | 40.64 | 48.97 | 44.88 |

## Interpretación
LEPR presenta mayor expresión en Obeso 1.
LEP y NTRK2 presentan menor expresión en Obeso 1.

Los datos son simulados y las diferencias deben
interpretarse considerando el tamaño muestral.

Código reproducible: metodo_1/scripts/visualizaciones.R
