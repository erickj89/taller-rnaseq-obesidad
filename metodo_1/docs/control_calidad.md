
# Control de calidad RNA-seq

Muestras: Abraham, Homer, Bart, Lisa y Maggie.

Herramientas: FastQC y MultiQC.

Resultados:
- Calidad por base elevada (aproximadamente Q35–Q37).
- Sin contaminación relevante por adaptadores.
- Advertencias de contenido GC y secuencias sobrerrepresentadas.
- Datos simulados con 1.320 o 1.328 registros por archivo R1/R2; en esta etapa no se había verificado la sincronía de las parejas.

Decisión: no aplicar fastp. Se conservan las lecturas originales para Salmon.

La revisión posterior de identificadores y sufijos se documenta en [comprobaciones_python_fastq.md](comprobaciones_python_fastq.md).