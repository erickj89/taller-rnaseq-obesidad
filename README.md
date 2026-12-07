
# Análisis RNA-seq de genes relacionados con la obesidad

## Objetivo
Identificar genes diferencialmente expresados entre individuos Obeso 1 y Normopeso mediante RNA-seq.

## Muestras
- Obeso 1: Abraham Simpson y Homer Simpson.
- Normopeso: Bart Simpson, Lisa Simpson y Maggie Simpson.

## Metodología
1. Control de calidad: FastQC y MultiQC.
2. Preprocesamiento: fastp, si es necesario.
3. Cuantificación de transcritos: Salmon.
4. Agrupación por gen: tximport.
5. Expresión diferencial: DESeq2.
6. Visualización e interpretación biológica.
