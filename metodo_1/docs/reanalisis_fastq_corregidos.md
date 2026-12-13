# Corrección de FASTQ y nuevo análisis RNA-seq

## 1. Problema detectado

Se identificaron errores de emparejamiento entre R1 y R2:
- Lecturas desordenadas.
- Identificadores duplicados.
- 128 registros adicionales idénticos por muestra.

## 2. Corrección

Se reconstruyeron las parejas utilizando sus identificadores.

| Muestra | Parejas reconstruidas |
|---|---:|
| Abraham | 1256 |
| Homer | 1256 |
| Bart | 1264 |
| Lisa | 1256 |
| Maggie | 1264 |

Los FASTQ originales se conservaron intactos.

## 3. Salmon y tximport

Se repitió la cuantificación con los FASTQ corregidos.

- Salmon: 100 % de mapeo en las cinco muestras.
- tximport: matriz de 37 genes × 5 muestras.

## 4. DESeq2

El ajuste predeterminado produjo un error en locfit.
Se utilizó fitType = "mean".

Comparación: Obeso 1 frente a Normopeso.

Resultado corregido:
- Gen significativo: LEPR.
- log2FC: +1.9622.
- padj: 0.003456.
- Criterio: padj < 0.05.

Comparación de análisis:
- FASTQ originales, método predeterminado: 3 genes.
- FASTQ originales, fitType = mean: 4 genes.
- FASTQ corregidos, fitType = mean: 1 gen.

## 5. Expresión normalizada de LEPR

| Abraham | Homer | Bart | Lisa | Maggie |
|---:|---:|---:|---:|---:|
| 80.36 | 52.96 | 10.42 | 20.79 | 20.90 |

## 6. Visualizaciones

![Volcano corregido](figuras/volcano_corregido.png)

![Heatmap corregido](figuras/heatmap_corregido.png)

## 7. Enriquecimiento funcional

- Herramienta: gprofiler2.
- Gen significativo: LEPR.
- Universo: 37 genes.
- Fuentes: GO:BP y Reactome.
- Corrección: FDR.
- Términos significativos: 0.

No se demostró enriquecimiento funcional significativo.

## 8. Conclusión

La corrección del emparejamiento modificó los resultados
de expresión diferencial.

Con los FASTQ corregidos y fitType = "mean",
LEPR fue el único gen estadísticamente significativo.

Los análisis originales se conservan para documentar
las diferencias metodológicas y sus consecuencias.
