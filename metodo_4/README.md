# Método 4: Alineamiento HISAT2. Salmon + tximport + DESeq2 sin ajuste

· Taller RNA-seq obesidad · Autor: Iván Monge Lobo

Análisis de expresión génica diferencial con datos simulados de RNA-seq de 8 personajes de Los Simpson, generados artificialmente para modelar diferencias genéticas relacionadas con la obesidad. El análisis se centra en un panel de 37 genes asociados a la obesidad.

## Tabla de contenidos

- [Objetivo](#objetivo)
- [Diseño experimental](#diseño-experimental)
- [Flujo de trabajo](#flujo-de-trabajo)
- [Requisitos](#requisitos)
- [Autor](#autor)

## Objetivo

Identificar qué genes relacionados con la obesidad están más o menos expresados en el grupo Obeso1 respecto a Normopeso, y valorar si los resultados apoyan su papel en el fenotipo.

## Diseño experimental

| Grupo | Muestras | n |
|-------|----------|---|
| Obeso1 | Abraham, Homer | 2 |
| Normopeso | Bart, Lisa, Maggie | 3 |

Criterio de significación: `padj < 0.05` y `|log2FC| > 0.58`.

## Flujo de trabajo

1. Control de calidad de las lecturas con FastQC y MultiQC. Alineamiento con HISAT2.
2. Cuantificación de transcritos con Salmon (`quant.sf` por muestra).
3. Agrupación por gen con tximport mediante la tabla `Transcrito_a_Gen.tsv`.
4. Normalización con VST y revisión de calidad con PCA.
5. Expresión diferencial con DESeq2.
6. Visualización: MA plot, volcano plot y heatmap, además de una tabla de expresión por persona y gen.

## Requisitos

- Linux, macOS o WSL
- [Conda](https://docs.conda.io/) o Miniconda
- Herramientas: FastQC, fastp, MultiQC, HISAT2, Qualimap.
- Salmon
- R y RStudio
- Paquetes: `tximport`, `DESeq2`, `EnhancedVolcano`, `ggplot2`, `pheatmap`, `ggrepel`, `tidyr`


```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("tximport", "DESeq2", "EnhancedVolcano"))
install.packages(c("ggplot2", "pheatmap", "ggrepel", "tidyr"))
```


## Autor

Iván Monge Lobo, [@tu-usuario](https://github.com/tu-usuario)

