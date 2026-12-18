
# Análisis comparativo de RNA-seq: genes relacionados con la obesidad

## Objetivo

Comparar diferentes estrategias de procesamiento y análisis de datos RNA-seq para estudiar cómo las herramientas bioinformáticas, el tratamiento de las lecturas y las decisiones estadísticas influyen en la identificación de genes diferencialmente expresados, e interpretar la función biológica de los genes identificados.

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

Preprocesamiento con Trimmomatic, cuantificación de transcritos con Salmon y análisis de expresión diferencial mediante tximport y edgeR.

### [Método 4: Alineamiento HISAT2. Salmon + tximport + DESeq2 sin ajuste](metodo_4/)

Alineamiento con HISAT2. Cuantificación mediante Salmon, agrupación con tximport y análisis con DESeq2 sin ajuste.

## Interpretación funcional

### [Enriquecimiento, red STRING y vía leptina-melanocortina](interpretacion_funcional/)

Análisis común a las metodologías, a partir de los 9 genes diferencialmente expresados del método 2:

- **Enriquecimiento funcional** con g:Profiler (GO:BP, KEGG, Reactome, WikiPathways) y Enrichr (incluidas DisGeNET y GWAS Catalog), frente al genoma completo y frente al panel de 37 genes.
- **Enriquecimiento por dirección del cambio:** genes más expresados en Obeso 1 y en Normopeso por separado.
- **Red de interacciones proteína-proteína** (STRING, *Homo sapiens*, confianza ≥ 0,4).
- **Esquema de la vía leptina-melanocortina** coloreado con el log2FC de cada gen.

## Resultados principales

| Resultado | Genes significativos |
|---|---|
| Método 1 · inicial | 3: LEPR ↑; LEP, NTRK2 ↓ |
| Método 1 · corregido (fitType "mean") | 1: LEPR ↑ |
| Método 2 | 9: LEPR, SH2B1, PCSK1, POMC ↑; MC4R, LEP, BDNF, NTRK2, CADM2 ↓ |
| Método 3 | 7: LEPR, PCSK1 ↑; MC4R, LEP, BDNF, NTRK2, CADM2 ↓ |
| Método 4 | 3: LEPR ↑; LEP, NTRK2 ↓ |

↑/↓: mayor/menor expresión en Obeso 1.

- **LEPR** es el único gen significativo en los cuatro resultados principales. Los demás genes mantienen el mismo sentido del cambio aunque no siempre alcancen significación.
- Los genes identificados forman un módulo conectado de la **vía leptina-melanocortina y de la señalización BDNF/TrkB**. En Obeso 1 aumentan los genes de la señal de leptina y del procesamiento de POMC, y disminuyen los del eje efector MC4R → BDNF → TrkB.
- **Frente al genoma**, los genes se enriquecen en hiperfagia, aumento del apetito, hambre/saciedad y señalización BDNF-TrkB. **Frente al panel de 37 genes**, el enriquecimiento es [completar con `interpretacion_funcional/resultados/tablas/00_resumen_enriquecimiento_por_conjunto.csv`], porque todo el panel ya está centrado en obesidad.

## Análisis comparativo

Se estudiaron las diferencias relacionadas con:

- El procesamiento y la validación de los FASTQ.
- Las herramientas de alineamiento y cuantificación.
- La normalización de los datos.
- Los métodos estadísticos y sus parámetros.
- Los genes diferencialmente expresados identificados y su interpretación funcional.

Cada metodología conserva sus propios scripts, resultados y documentación para facilitar su reproducción y comparación.

## Limitaciones

Datos simulados de un panel preseleccionado de 37 genes, con 2 frente a 3 muestras y el grupo confundido con la edad (adultos frente a niños). Los resultados son exploratorios: dependen de las decisiones técnicas y estadísticas y no permiten inferir causalidad.

## Organización

- `metodo_1/`: análisis Salmon + DESeq2.
- `metodo_2/`: análisis BWA + DESeq2.
- `metodo_3/`: análisis Salmon + edgeR.
- `metodo_4/`: análisis Salmon + DESeq2 sin ajuste.
- `interpretacion_funcional/`: enriquecimiento funcional, red STRING y vía leptina-melanocortina.
- [comparativa.md](comparativa.md): análisis comparativo, discusión, conclusiones y referencias bibliográficas.
