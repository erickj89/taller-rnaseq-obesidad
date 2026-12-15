# Método 1: Salmon + tximport + DESeq2

## Objetivo

Documentar el análisis de expresión diferencial mediante Salmon, tximport y DESeq2, así como las comprobaciones realizadas para evaluar cómo cambian los resultados según el procesamiento de los FASTQ y las decisiones estadísticas.

## Datos analizados

- **Obeso 1:** Abraham Simpson y Homer Simpson.
- **Normopeso:** Bart Simpson, Lisa Simpson y Maggie Simpson.
- **Referencia:** 706 transcritos correspondientes a 37 genes.

## Desarrollo del análisis

El procedimiento se desarrolló en las siguientes etapas:

1. **Control de calidad:** FastQC y MultiQC.
2. **Cuantificación inicial:** Salmon sobre los FASTQ originales.
3. **Importación y análisis:** tximport y DESeq2. Se identificaron inicialmente **3 genes significativos**.
4. **Comprobación de FASTQ:** mediante Python se detectaron inconsistencias de emparejamiento y registros duplicados idénticos.
5. **Reconstrucción:** se recuperaron y verificaron las parejas R1/R2.
6. **Nueva cuantificación:** Salmon y tximport sobre los FASTQ corregidos.
7. **Reanálisis estadístico:** DESeq2 con `fitType = "mean"` identificó **1 gen significativo**.
8. **Pruebas de sensibilidad:** se evaluaron distintos ajustes de dispersión y formas de introducir los recuentos en DESeq2, obteniéndose resultados de **9 y 10 genes significativos** en las variantes con dispersiones individuales.

También se documentaron las pruebas que produjeron errores de ajuste.

Los resultados corresponden a **configuraciones analíticas diferentes** y se conservan por separado.

## Documentación

Los documentos se encuentran en [`docs/`](docs/):

- [Control de calidad](docs/control_calidad.md)
- [Cuantificación inicial](docs/cuantificacion_salmon.md)
- [Importación con tximport](docs/importacion_tximport.md)
- [Expresión diferencial inicial](docs/expresion_diferencial.md)
- [Visualizaciones](docs/visualizaciones.md)
- [Interpretación y enriquecimiento funcional](docs/interpretacion_enriquecimiento.md)
- [Comprobaciones y reconstrucción de FASTQ](docs/comprobaciones_python_fastq.md)
- [Reanálisis con FASTQ corregidos](docs/reanalisis_fastq_corregidos.md)
- [Pruebas de sensibilidad de DESeq2](docs/pruebas_sensibilidad_deseq2.md)

## Reproducibilidad

La carpeta [`scripts/`](scripts/) contiene el código utilizado para los análisis originales, los reanálisis y las comprobaciones posteriores.

Se incluyen los comandos Python recuperados de la terminal, los scripts para verificar y reconstruir FASTQ y el código de las pruebas estadísticas.

Los archivos de entrada y los resultados generados se mantienen separados del código.

## Alcance

Este método constituye una de las rutas analíticas documentadas en el repositorio. Sus resultados permiten estudiar la influencia del procesamiento de lecturas, la cuantificación y el modelado estadístico sobre la identificación de genes diferencialmente expresados.

## Autor

Erick Fernández, [@erickj89](https://github.com/erickj89)
