
# Análisis comparativo de RNA-seq: genes relacionados con la obesidad

## Objetivo

Comparar diferentes estrategias de procesamiento y análisis de datos RNA-seq para estudiar cómo las herramientas bioinformáticas, el tratamiento de las lecturas y las decisiones estadísticas influyen en la identificación de genes diferencialmente expresados.

## Datos analizados

Se utilizaron datos simulados correspondientes a cinco individuos:

- **Obeso 1:** Abraham Simpson y Homer Simpson.
- **Normopeso:** Bart Simpson, Lisa Simpson y Maggie Simpson.

La referencia contiene 706 transcritos correspondientes a 37 genes.

## Metodologías

### [Método 1: Salmon + tximport + DESeq2](metodo_1/)

Cuantificación mediante Salmon, análisis con DESeq2, comprobación y reconstrucción de FASTQ, y evaluación de diferentes configuraciones estadísticas.

### [Método 2: BWA + SAMtools + DESeq2](metodo_2/)

Alineamiento de lecturas, cuantificación por gen y análisis de expresión diferencial.

### [Método 3: Trimmomatic + Salmon + edgeR](metodo_3/)

Preprocesamiento con Trimmomatic, cuantificación de transcritos con Salmon y análisis de expresión diferencial mediante tximport y edgeR

### [Método 4: Alineamiento HISAT2. Salmon + tximport + DESeq2 sin ajuste](metodo_4/)

Alineamiento con HISAT2. Cuantificación mediante Salmon, agrupación con tximport y análisis con DESeq2 sin ajuste.

## Análisis comparativo

Se estudiaron las diferencias relacionadas con:

- El procesamiento y la validación de los FASTQ.
- Las herramientas de alineamiento y cuantificación.
- La normalización de los datos.
- Los métodos estadísticos y sus parámetros.
- Los genes diferencialmente expresados identificados.

Cada metodología conserva sus propios scripts, resultados y documentación para facilitar su reproducción y comparación.

## Organización

- `metodo_1/`: análisis Salmon + DESeq2.
- `metodo_2/`: análisis BWA + DESeq2.
- `metodo_3/`: análisis Salmon + edgeR.
- `metodo_4/`: análisis Salmon + DESeq2 sin ajuste.
- [comparativa.md](comparativa.md): análisis comparativo, discusión, conclusiones y referencias bibliográficas.
