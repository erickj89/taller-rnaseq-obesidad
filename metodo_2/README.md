# Método 2: BWA + SAMtools + DESeq2

Alineamiento de lecturas, cuantificación por gen y análisis de expresión diferencial.

## Objetivo

Documentar el análisis de expresión diferencial mediante el alineamiento de las lecturas con BWA-MEM, la cuantificación de fragmentos por gen con SAMtools y el análisis estadístico con DESeq2, así como las comprobaciones realizadas para detectar y resolver las incidencias encontradas en los FASTQ.

## Datos analizados

* **Obeso 1:** Abraham Simpson y Homer Simpson.
* **Normopeso:** Bart Simpson, Lisa Simpson y Maggie Simpson.
* **Referencia:** 706 transcritos correspondientes a 37 genes.

## Desarrollo del análisis

El procedimiento se desarrolló en las siguientes etapas:

1. **Control de calidad:** FastQC sobre los FASTQ originales, filtrado con fastp, segundo FastQC sobre los FASTQ filtrados e informe conjunto con MultiQC. Ninguna lectura se descartó y la calidad fue alta (≈ 94 % de bases ≥ Q30).
2. **Indexado de la referencia:** `bwa index` sobre el transcriptoma de referencia.
3. **Alineamiento inicial en modo pareado:** BWA-MEM se detuvo con el error `paired reads have different names` y generó ficheros SAM sin lecturas alineadas.
4. **Comprobación de FASTQ:** mediante `diff` y `comm` sobre los nombres de las lecturas se detectó que R1 y R2 no contienen los mismos fragmentos en cuatro genes (CNR1 y GPR151 solo en R1; KSR2 y UBR2 solo en R2). Reordenar los ficheros no resolvió el problema.
5. **Alineamiento corregido:** R1 y R2 de cada muestra se unieron en un único fichero y se alinearon como single-end con BWA-MEM, para no perder las lecturas sin pareja. Se alineó el 99,96-100 % de las lecturas.
6. **Procesado y calidad del alineamiento:** conversión, ordenación e indexado de los BAM con SAMtools y evaluación con Qualimap. La calidad de mapeo media es baja (MAPQ ≈ 0,6) porque los transcritos de un mismo gen comparten exones, lo que justifica agregar los recuentos por gen.
7. **Cuantificación por gen:** recuento de fragmentos únicos por gen con SAMtools y awk, agregando los transcritos de cada gen con `Transcrito_a_Gen.tsv`. Una comprobación detectó 7 fragmentos (< 1 %) asignados a dos genes a la vez, que se descartaron del conteo final. Se obtuvo una matriz de 37 genes × 5 muestras.
8. **Análisis estadístico:** DESeq2 en R. Los factores de normalización fueron 1,00 en todas las muestras. Al fallar el ajuste estándar de la dispersión por la escasa variabilidad intragrupo, se emplearon las estimaciones de dispersión gen a gen y la prueba de Wald. Con p ajustado (Benjamini-Hochberg) < 0,05 y |log2FC| > 0,58 se identificaron **9 genes diferencialmente expresados**: LEPR, SH2B1, PCSK1 y POMC sobreexpresados en Obeso 1, y MC4R, BDNF, NTRK2, LEP y CADM2 infraexpresados.
9. **Visualizaciones:** PCA (PC1 ≈ 96 % de la varianza, que separa ambos grupos), volcano plot, heatmap con agrupamiento jerárquico (clasificación correcta de todas las muestras) y tabla de expresión por persona y gen.

También se documentaron los intentos que no funcionaron (alineamiento pareado y reordenación de los FASTQ) y las comprobaciones que llevaron a cada decisión.

## Documentación

Los documentos se encuentran en `docs/`:

* [Control de calidad](docs/control_calidad.md)
* [Incidencia en los FASTQ pareados](docs/incidencia_fastq_pareados.md)
* [Alineamiento con BWA-MEM](docs/alineamiento_bwa.md)
* [Calidad del alineamiento con Qualimap](docs/calidad_alineamiento_qualimap.md)
* [Cuantificación por gen](docs/cuantificacion_por_gen.md)
* [Expresión diferencial con DESeq2](docs/expresion_diferencial_deseq2.md)
* [Visualizaciones](docs/visualizaciones.md)
* [Interpretación biológica](docs/interpretacion.md)

## Reproducibilidad

La carpeta `scripts/` contiene el código utilizado:

* [`procesado_wsl.txt`](scripts/procesado_wsl.txt): comandos ejecutados en WSL (entorno conda *Tema4*), desde el control de calidad hasta la matriz de conteos, con la explicación y el resultado de cada paso, incluidos los diagnósticos del problema de emparejamiento.
* [`analisis_DESeq2.Rmd`](scripts/analisis_DESeq2.Rmd): análisis estadístico en R (normalización, DESeq2 y figuras), con las explicaciones y la interpretación de los resultados.

Los archivos de entrada y los resultados se mantienen separados del código:

* `datos/`: matriz de conteos (`matriz_conteos.tsv`), diseño de las muestras (`Design.csv`) y correspondencia transcrito-gen (`Transcrito_a_Gen.tsv`).
* `resultados/figuras/`: figuras de control de calidad, alineamiento y expresión diferencial.
* `resultados/tablas/`: tabla de genes diferencialmente expresados.

```
metodo_2/
├── README.md
├── docs/          <- documentación detallada de cada etapa
├── scripts/       <- código de WSL y de R
├── datos/         <- archivos de entrada del análisis en R
└── resultados/
    ├── figuras/
    └── tablas/
```

## Herramientas

| Etapa | Herramientas |
|---|---|
| Control de calidad | FastQC, fastp, MultiQC |
| Alineamiento | BWA-MEM |
| Procesado y calidad del alineamiento | SAMtools, Qualimap |
| Cuantificación | SAMtools + awk |
| Expresión diferencial | DESeq2 (R) |
| Visualización | ggplot2, ggrepel, EnhancedVolcano, pheatmap |

## Alcance

Este método constituye una de las rutas analíticas documentadas en el repositorio. A diferencia del Método 1, que cuantifica con Salmon y tximport sobre FASTQ reconstruidos, este método alinea las lecturas como single-end para conservar las que no tienen pareja y cuantifica fragmentos únicos por gen. Sus resultados permiten comparar cómo influyen el tratamiento de las lecturas sin pareja, la estrategia de cuantificación y el ajuste de la dispersión sobre la identificación de genes diferencialmente expresados.

**Limitaciones:** reducido tamaño muestral (2 frente a 3), datos simulados de baja profundidad (≈ 1.250 fragmentos por muestra), confusión entre grupo y edad (Obeso 1: adultos; Normopeso: niños) y análisis válido solo a nivel de gen, no de transcrito.

## Autor

Iria Moya, [@iriamoya](https://github.com/iriamoya)
