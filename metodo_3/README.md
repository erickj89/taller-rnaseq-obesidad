# Método 3: Salmon + tximport + edgeR

## Objetivo

## Objetivo

Documentar y ejecutar de forma reproducible un flujo de análisis de expresión diferencial en RNA-seq (**Método 3**) sobre lecturas *paired-end* mediante control de calidad con **FastQC**/**MultiQC**, recorte conservador con **Trimmomatic**, cuantificación con **Salmon**, agregación a nivel génico con **tximport** (`lengthScaledTPM`) y contraste estadístico quasi-verosímil con **edgeR** (`glmQLFit` / `glmQLFTest`, `FDR < 0,05` y `|log2FC| > 0,58`) para comparar **Sobrepeso/Obeso 1** frente a **Normopeso** sobre la referencia de 706 transcritos (37 genes), manteniendo la trazabilidad del entorno y los resultados dentro de una rama independiente del repositorio.

## Datos analizados

- **Sobrepeso/Obeso 1 (`n = 2`):** Abraham Simpson y Homero Simpson.
- **Normopeso (`n = 3`):** Bart Simpson, Lisa Simpson y Maggie Simpson.
- **Referencia:** 706 transcritos correspondientes a 37 genes.

## Desarrollo del análisis

El flujo se organiza en cinco etapas secuenciales, desde las lecturas crudas *paired-end* (`151 pb`) hasta la obtención de genes diferencialmente expresados:

1. **Control de calidad inicial (`FastQC` + `MultiQC`):** Se evalúan las 10 lecturas crudas (R1 y R2, `151 pb`) y se consolidan las métricas con `MultiQC` (calidad Phred, adaptadores, duplicación, contenido GC y bases `N`) para establecer una línea base antes de recortar.
2. **Recorte conservador (`Trimmomatic PE`):** Se aplican `ILLUMINACLIP:TruSeq3-PE.fa:2:30:10`, `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:20` y `MINLEN:50` para eliminar adaptadores y tramos de baja calidad conservando pares sincronizados (`*_paired.fastq.gz`) y longitudes útiles (`>= 50 pb`).
3. **Control de calidad post-filtrado (`FastQC` + `MultiQC`):** Se revisan las lecturas `*_paired.fastq.gz` para comprobar la retención de pares, el rango de longitudes (`50–150 pb`), la calidad resultante y la ausencia de bases ambiguas (`N`) antes de cuantificar.
4. **Cuantificación de transcritos (`Salmon`):** Se construye el índice sobre `Referencia.fasta` (`-k 31`) y se estiman las abundancias de los `706` transcritos por muestra (`-l A`), vinculándolos a los `37` genes mediante `Transcrito_a_Gen.tsv`.
5. **Expresión diferencial (`tximport` + `edgeR`):** Se agregan los recuentos a nivel de gen (`countsFromAbundance = "lengthScaledTPM"`), se filtran genes poco informativos (`filterByExpr`), se normalizan las librerías mediante **TMM** (`calcNormFactors`) y se ajusta un modelo lineal generalizado quasi-verosímil (`glmQLFit` / `glmQLFTest`) para comparar **Sobrepeso/Obeso 1** frente a **Normopeso**. Con `FDR < 0,05` y `|log2FC| > 0,58` se identifican **7 genes diferenciales** (`LEPR` y `PCSK1` sobreexpresados; `MC4R`, `BDNF`, `NTRK2`, `LEP` y `CADM2` infraexpresados), detallados en **Resumen de resultados** y guardados en `05_resultados_R/`.

## Documentación

La documentación detallada de cada etapa y decisión se encuentra en [`docs/`](docs/):

- [Control de calidad](docs/control_calidad.md)
- [Cuantificación con Salmon](docs/cuantificacion_salmon.md)
- [Importación con tximport](docs/importacion_tximport.md)
- [Expresión diferencial con edgeR](docs/expresion_diferencial.md)
- [Visualizaciones](docs/visualizaciones.md)
- [Interpretación y enriquecimiento funcional](docs/interpretacion_enriquecimiento.md)
- [Comprobaciones y depuración de datos](docs/comprobaciones_datos.md)
- [Pruebas de sensibilidad](docs/pruebas_sensibilidad.md)

## Reproducibilidad

La carpeta [`scripts/`](scripts/) contiene el código reproducible utilizado en el análisis:

- Scripts de shell/Bash para control de calidad y cuantificación con **Salmon**.
- Scripts en R para importación con **tximport**, modelado con **edgeR**, pruebas de sensibilidad y generación de figuras.
- *(Opcional)* Scripts auxiliares en Python o R para verificaciones de integridad, formatos o limpieza.

Para ejecutar el flujo de forma ordenada, se recomienda revisar primero los parámetros y rutas al inicio de cada script y documentar cualquier cambio relevante en `docs/` junto con commits descriptivos en la rama del Método 3.
