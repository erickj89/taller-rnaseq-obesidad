# Verificación y reconstrucción de FASTQ con Python

Este documento complementa [el reanálisis ya publicado](reanalisis_fastq_corregidos.md). Registra **cómo se detectó y corrigió** la incidencia de los FASTQ del análisis Salmon + tximport + DESeq2, sin repetir sus resultados estadísticos.

## 1. Momento de la comprobación

Tras el control de calidad, la primera cuantificación con Salmon y el primer análisis de DESeq2, se revisó la correspondencia entre los dos extremos de las lecturas. Una tasa alta de asignación de Salmon no comprobaba por sí misma la identidad, orientación ni sincronización de R1/R2.

Los archivos originales se mantuvieron intactos durante la verificación y reparación.

## 2. Diagnóstico original (Python)

Se recuperó el **registro de terminal con los cinco bloques Python ejecutados, sus salidas y la nueva cuantificación Salmon**: [`registro_original_terminal_fastq.txt`](../scripts/registro_original_terminal_fastq.txt). Para volver a ejecutar el diagnóstico sin copiar bloques de terminal: [`01_comprobar_fastq.py`](../scripts/01_comprobar_fastq.py).

**Comprobación 1.** Se agruparon los registros por identificador base, eliminando el sufijo `/1` o `/2`, y se contaron los identificadores con una aparición de cada extremo. Se observaron **1.128** (Abraham, Homer, Lisa) o **1.136** (Bart, Maggie) parejas sin multiplicidad; este número **no es el total de parejas finalmente recuperadas**.

**Comprobación 2.** Se contó cuántas veces aparecía cada sufijo `/1` y `/2` por identificador base, **sumando los registros de los dos ficheros**. Por tanto, las etiquetas `(1,2)` y `(2,1)` **no indican** cuántas veces apareció un ID en los archivos físicos R1 y R2, sino sus cantidades de extremos `/1` y `/2`.

| Muestras | IDs con `/1` y `/2` una vez `(1,1)` | IDs `(1,2)` | IDs `(2,1)` | Total de IDs base |
|---|---:|---:|---:|---:|
| Abraham, Homer, Lisa | 1.128 | 64 | 64 | **1.256** |
| Bart, Maggie | 1.136 | 64 | 64 | **1.264** |

**Comprobación 3.** Para los nombres completos repetidos (incluido `/1` o `/2`), se compararon secuencia y calidad. Se obtuvieron **128 grupos de registros repetidos idénticos por muestra**, sin grupos repetidos de contenido diferente. En estos archivos corresponden a **128 copias sobrantes por muestra**, verificadas antes de eliminarlas.

## 3. Reconstrucción y verificación

**Comprobación 4.** Se volvió a leer cada muestra. Para cada ID base se conservó una copia de `/1` y una de `/2`, exigiendo que cualquier repetición adicional del mismo extremo tuviera **secuencia y calidad idénticas**. Se escribieron dos nuevos archivos `.fastq.gz` sincronizados, en la carpeta `resultados/fastq_corregidos/`.

**Comprobación 5.** Se reabrieron los dos FASTQ generados y se comparó la lista completa de ID base, posición por posición. El registro de terminal devolvió `OK` para las cinco muestras.

| Muestra | Registros en **cada** archivo original (R1 y R2) | Parejas sincronizadas al finalizar | Comprobación |
|---|---:|---:|---|
| Abraham | 1.320 | **1.256** | OK |
| Homer | 1.320 | **1.256** | OK |
| Bart | 1.328 | **1.264** | OK |
| Lisa | 1.320 | **1.256** | OK |
| Maggie | 1.328 | **1.264** | OK |

La eliminación se limitó a **copias exactamente repetidas por ID, secuencia y calidad** en este conjunto simulado; **no** es una estrategia general de eliminación de duplicados biológicos de RNA-seq.

## 4. Reproducción del procedimiento

Los scripts listados a continuación se extrajeron y organizaron a partir de los comandos recuperados. El registro de terminal original se conserva por separado para disponer tanto de la procedencia como de archivos ejecutables desde el repositorio.

Requisitos: Python 3, módulo estándar `gzip`, los diez FASTQ originales y Salmon con su índice previamente construido a partir de `Referencia.fasta` (véase [cuantificación inicial](cuantificacion_salmon.md)). Situarse en la raíz del repositorio.

```bash
# 1. Diagnóstico. No modifica los datos.
python3 metodo_1/scripts/01_comprobar_fastq.py --entrada "/ruta/a/TallerGrupal_Ficheros/Fastqs"

# 2. Reconstrucción en una carpeta nueva y verificación R1/R2.
python3 metodo_1/scripts/02_reconstruir_fastq.py \
  --entrada "/ruta/a/TallerGrupal_Ficheros/Fastqs" \
  --salida resultados/fastq_corregidos

# 3. Nueva cuantificación paired-end (usa el índice Salmon disponible).
bash metodo_1/scripts/03_cuantificar_salmon_corregido.sh "/ruta/al/indice_salmon"
```

La cuantificación reconstruida dio **100 % de asignación** en las cinco muestras, conforme a [los resultados del reanálisis](reanalisis_fastq_corregidos.md). A continuación se utilizó el script ya existente [`tximport_corregido.R`](../scripts/tximport_corregido.R), que crea `resultados/tximport_corregido/txi.rds`. Ese archivo sirve de entrada a las [comprobaciones DESeq2](pruebas_sensibilidad_deseq2.md).

**Dependencia local existente:** antes de ejecutar `tximport_corregido.R`, la ruta del fichero `Transcrito_a_Gen.tsv` dentro de ese script debe apuntar a la ubicación real del archivo; no se modificó el código original de importación.
