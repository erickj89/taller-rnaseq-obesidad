> **Análisis inicial:** estos archivos proceden de los FASTQ originales, antes de detectar y corregir la incidencia R1/R2. La nueva importación se documenta en [reanalisis_fastq_corregidos.md](reanalisis_fastq_corregidos.md).

# Importación y agrupación por gen con tximport

## Herramienta
RStudio y paquete tximport.

## Datos de entrada
Cinco archivos quant.sf generados por Salmon.
Archivo Transcrito_a_Gen.tsv para relacionar transcritos con genes.

## Procedimiento
1. Definir las cinco muestras.
2. Localizar los archivos quant.sf.
3. Importar la correspondencia transcrito-gen.
4. Ejecutar tximport para agrupar los transcritos por gen.
5. Verificar y guardar la matriz obtenida.

Código reproducible: metodo_1/scripts/tximport.R

## Resultados
Matriz de 37 genes y 5 muestras.

Ejemplo:
BDNF: 32 recuentos en Abraham y Homer;
56 recuentos en Bart, Lisa y Maggie.

Archivos locales:
- resultados/tximport/txi.rds
- resultados/tximport/matriz_genes.csv

## Interpretación
La matriz contiene estimaciones de recuentos por gen
y constituye la entrada para el análisis con DESeq2.
Las diferencias observadas todavía no implican
significación estadística.
