# Método 3: Salmon + tximport + edgeR

> **Rama de trabajo:** Este método se desarrolla en una rama independiente del repositorio para aislar los scripts, parámetros y resultados intermedios sin interferir con el resto del pipeline común ni con otros métodos.

## Objetivo

Documentar de forma reproducible el flujo de cuantificación de transcritos y análisis de expresión diferencial mediante **Salmon**, **tximport** y **edgeR**, evaluando cómo influyen el control de calidad/limpieza de lecturas FASTQ, la agregación a nivel génico y las decisiones de modelado estadístico en los genes diferencialmente expresados (DEGs).

## Datos analizados

- **Grupos / condiciones:** *[Indica aquí tus grupos, p. ej., Caso/Tratamiento vs. Control, o los sujetos/muestras asignados a cada condición]*
- **Referencia:** *[Indica el transcriptoma/genoma de referencia, número de transcritos y genes analizados, p. ej., X transcritos correspondientes a Y genes]*
- **Organización de datos:** Los archivos crudos (`.fastq.gz`) y los resultados pesados generados se mantienen fuera o excluidos del control de versiones según `.gitignore`, conservando en el repositorio el código, las tablas resumen/resultados clave y la documentación.

## Desarrollo del análisis

El flujo se ha estructurado en etapas verificables para poder rastrear cualquier cambio entre versiones del análisis:

1. **Control de calidad inicial:** Evaluación de lecturas crudas con **FastQC** y consolidación de métricas con **MultiQC** (revisión de calidad por base, contenido GC, adaptadores y duplicación).
2. **Cuantificación de transcritos:** Estimación de abundancias con **Salmon** (`salmon quant`) sobre los archivos FASTQ, registrando tasas de mapeo y parámetros empleados.
3. **Importación y agregación a gen:** Carga de los archivos `quant.sf` en R mediante **tximport** para obtener matrices de recuentos y *offsets* / longitudes efectivas adaptadas a **edgeR**.
4. **Filtrado y normalización en edgeR:** Filtrado de genes con baja expresión (`filterByExpr`), normalización de composición de librerías (`calcNormFactors` — TMM) y estimación de dispersiones (`estimateDisp`).
5. **Análisis de expresión diferencial:** Ajuste del modelo estadístico en **edgeR** *(indica si usaste diseño clásico con `exactTest` o modelos lineales generalizados con `glmQLFit` / `glmQLFTest`)* y registro de los genes significativos bajo los umbrales definidos *(p. ej., FDR < 0.05 y |log2FC| > X)*.
6. **Comprobaciones y depuración de FASTQ / datos:** *[Adapta este bloque a lo que hayas verificado en tu flujo: p. ej., revisión de emparejamiento R1/R2, duplicados, nombres de muestras o consistencia de identificadores entre Salmon, tximport y anotación]*.
7. **Pruebas de sensibilidad y contrastes:** Comparación del impacto de modificar criterios clave (filtrado de baja expresión, método de normalización, modelo de dispersión/ajuste o umbral de FDR/log2FC) sobre el número y la identidad de los genes significativos.

Cada configuración analítica se documenta por separado para evitar mezclar resultados preliminares con versiones depuradas.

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
