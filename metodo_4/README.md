# Método 4: Alineamiento HISAT2. Salmon + tximport + DESeq2 sin ajuste


Análisis de expresión génica diferencial con datos simulados de RNA-seq de 8 personajes de Los Simpson, generados artificialmente para modelar diferencias genéticas relacionadas con la obesidad. El análisis se centra en un panel de 37 genes asociados a la obesidad.

## Tabla de contenidos

- [Objetivo](#objetivo)
- [Datos analizados](#datos-analizados)
- [Flujo de trabajo](#flujo-de-trabajo)
- [Documentación](#documentación)
- [Reroducibilidad](#reproducibilidad)
- [Requisitos](#requisitos)
- [Autor](#autor)

## Objetivo

Identificar qué genes relacionados con la obesidad están más o menos expresados en el grupo Obeso1 respecto a Normopeso, y valorar si los resultados apoyan su papel en el fenotipo. Para ello se realiza un control de calidad con FastQC/MultiQC, cuantificación con Salmon de 706 transcritos (37 genes), agregación con tximport y expresión génica diferencial de Obeso 1 frente a Normopeso con DESeq2 y sus parámetros sin ajustes estadísticos.

## Datos analizados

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

## Documentación

La documentación detallada de cada etapa y decisión se encuentra en [`docs/`](docs/):

1. [Control de calidad de las lecturas con FastQC y MultiQC. Alineamiento con HISAT2](docs/01_QC_raw_HISAT2.md)
2. [Cuantificación de transcritos con Salmon (`quant.sf` por muestra](docs/02_quant_salmon.md)
3. [Agrupación por gen con tximport, expresión diferencial con DESEq2](docs/03_tximport_DESEq2_visualización_resultados.md)
4. [Visualización de resultados](docs/03_tximport_DESEq2_visualización_resultados.md)

## Reproducibilidad
La carpeta [`scripts/`](scripts/)contiene el código reproducible utilizado en el análisis:

1. Scripts de shell/Bash para control de calidad, alineamiento HISAT2 y cuantificación con Salmon
2. Scripts en R para agregación con tximport, modelado con DESEq2 y representación gráfica
   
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

Iván Monge Lobo, [@IvanML93](https://github.com/IvanML93)

