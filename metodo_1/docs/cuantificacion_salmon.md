# Cuantificación de RNA-seq con Salmon

## Herramienta
Salmon 2.12.0 (entorno Conda: salmon).

## Muestras
- Obeso 1: AbrahamSimpson, HomerSimpson.
- Normopeso: BartSimpson, LisaSimpson, MaggieSimpson.

## Referencia
Archivo: Referencia.fasta
Ubicación: TallerGrupal_Ficheros/

## Construcción del índice
salmon index -t Referencia.fasta -i indice_salmon

## Cuantificación
for muestra in AbrahamSimpson HomerSimpson BartSimpson LisaSimpson MaggieSimpson
do
  salmon quant \
    -i indice_salmon \
    -l A \
    -1 Fastqs/${muestra}_R1.fastq.gz \
    -2 Fastqs/${muestra}_R2.fastq.gz \
    -p 4 \
    -o ~/taller-rnaseq-obesidad/resultados/salmon/$muestra
done

## Resultados

| Muestra | Procesados | Mapeados | Porcentaje |
|---|---:|---:|---:|
| Abraham | 1320 | 1318 | 99.85% |
| Homer | 1320 | 1319 | 99.92% |
| Bart | 1328 | 1326 | 99.85% |
| Lisa | 1320 | 1314 | 99.55% |
| Maggie | 1328 | 1324 | 99.70% |

## Interpretación
Las cinco muestras presentan tasas de mapeo superiores
al 99.5%, indicando una excelente correspondencia
con el transcriptoma de referencia utilizado.

La cuantificación produjo cinco archivos quant.sf,
que servirán como entrada para tximport.

**Alcance del resultado inicial:** estos porcentajes describen la asignación de Salmon, **no** verifican que los FASTQ R1/R2 estuvieran sincronizados. La incidencia se detectó después: [comprobaciones_python_fastq.md](comprobaciones_python_fastq.md).