
# Control de calidad RNA-seq

Muestras: Abraham, Homer, Bart, Lisa y Maggie.

Herramientas: FastQC y MultiQC.

Resultados:
- Calidad por base elevada (aproximadamente Q35–Q37).
- Sin contaminación relevante por adaptadores.
- Advertencias de contenido GC y secuencias sobrerrepresentadas.
- Datos simulados con aproximadamente 1.300 pares de lecturas por muestra.

Decisión: no aplicar fastp. Se conservan las lecturas originales para Salmon.
