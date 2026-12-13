# DESeq2: registro de pruebas y sensibilidad estadística

Complementa el [análisis original](expresion_diferencial.md) y el [reanálisis con FASTQ corregidos](reanalisis_fastq_corregidos.md). **No reemplaza ninguno de esos documentos ni sus figuras**. Se mantuvieron las mismas cinco muestras, el contraste **Obeso 1 frente a Normopeso**, el diseño `~ grupo` y el umbral **padj < 0,05**. Se analizaron 37 genes simulados.

## 1. Secuencia de comprobaciones

Los nombres A–G identifican **variantes técnicas del mismo análisis**, no muestras o experimentos distintos. Se indican los resultados registrados durante las pruebas; los errores no cuentan como cero genes significativos.

| Etapa | Entrada | Procedimiento DESeq2 | Resultado documentado |
|---|---|---|---|
| **A** | Salmon original → `tximport` | `DESeq(dds)` predeterminado | **3 genes:** LEPR, LEP, NTRK2. Primer análisis, antes de detectar la incidencia FASTQ. |
| **B** | Mismos datos originales → `tximport` | `DESeq(dds, fitType = "mean")` | **4 genes:** LEPR, LEP, NTRK2, MC4R. |
| **C** | FASTQ reconstruidos → Salmon → `tximport` | `DESeq(dds)` predeterminado | **Error de ajuste** (`locfit`: `newsplit: out of vertex space`). |
| **D** | FASTQ reconstruidos → Salmon → `tximport` | `fitType = "mean"` | **1 gen:** LEPR. |
| **E** | FASTQ reconstruidos → Salmon → recuentos directos `round(txi$counts)` | `fitType = "mean"` | **Intento con error** de ajuste de la curva de dispersión registrado durante la exploración. |
| **F** | FASTQ reconstruidos → Salmon → recuentos directos | Dispersión estimada por gen + `nbinomWaldTest()` | **9 genes:** BDNF, CADM2, LEP, LEPR, MC4R, NTRK2, PCSK1, POMC y SH2B1. |
| **G** | FASTQ reconstruidos → Salmon → objeto completo `tximport` | Dispersión estimada por gen + `nbinomWaldTest()` | **10 genes:** los nueve de F y FTO. |

**Orden del trabajo:** primero se conservó el resultado inicial, después se examinó el problema de emparejamiento y se volvió a cuantificar. Las variantes A/B y C/D aíslan el uso de datos originales frente a corregidos con diferentes ajustes. Finalmente se exploraron los recuentos directos y la dispersión gen a gen (E/F/G). Las letras facilitan seguir las comparaciones de entrada y modelo; no atribuyen una fecha individual no documentada a cada ejecución.

## 2. Qué cambia y qué muestra cada contraste

| Comparación | Cambio controlado | Observación |
|---|---|---|
| A → B | Mismos datos originales; ajuste de dispersión predeterminado frente a `mean`. | De 3 a 4 genes. |
| B → D | Mismo `fitType = "mean"`; datos originales frente a FASTQ reconstruidos y nueva cuantificación. | De 4 a 1 gen. |
| D → G | Misma entrada corregida de `tximport`; ajuste con tendencia común frente a dispersiones individuales. | De 1 a 10 genes. |
| F → G | Misma cuantificación corregida y misma prueba gen a gen; `DESeqDataSetFromMatrix(round(txi$counts))` frente a `DESeqDataSetFromTximport(txi)`. | De 9 a 10 genes; se añadió FTO. |

En **F**, el objeto se construyó con los recuentos redondeados y sin la información adicional de longitud efectiva incorporada por `DESeqDataSetFromTximport()`; en **G** se utilizó el objeto `tximport` completo. Por eso se documentan como **dos entradas estadísticas diferentes**, aunque deriven de la misma cuantificación Salmon. No se asigna la diferencia de FTO a un factor aislado sin una prueba adicional controlada.

Las pruebas **F y G** utilizaron `estimateSizeFactors()`, `estimateDispersionsGeneEst()`, la asignación de las dispersiones individuales y `nbinomWaldTest()`. Esta decisión **no equivale al ajuste estándar** de DESeq2, que estabiliza la estimación de dispersión mediante una tendencia común. Con pocas muestras simuladas, estas decisiones pueden modificar marcadamente la significación; **más genes no implica automáticamente mayor validez**.

## 3. Scripts y resultados reproducibles

| Etapas | Código | Entrada / salida |
|---|---|---|
| A | [`DESeq2.R`](../scripts/DESeq2.R) (ya publicado) | `resultados/tximport/txi.rds` → `resultados/deseq2/`. |
| B y D | [`DESeq2_corregido.R`](../scripts/DESeq2_corregido.R) (ya publicado) | `resultados/tximport/txi.rds` y `resultados/tximport_corregido/txi.rds`. |
| A–G, contrastes controlados | [`comparacion_metricas.R`](../scripts/comparacion_metricas.R) (añadido) | Ambas entradas `.rds` → `resultados/comparacion_metricas/`. |

El nuevo script permite ejecutar las **siete variantes por separado**, captura sus resultados o mensajes de error, guarda `A_DESeq2.csv`–`G_DESeq2.csv` cuando hay resultados, `resumen_A_G.csv` y `sessionInfo.txt`. No reutiliza el ajuste de una prueba en otra. Desde la raíz del repositorio, después de generar los dos objetos `txi.rds`:

```bash
Rscript metodo_1/scripts/comparacion_metricas.R
```

**Lectura de los errores:** las incidencias de C y E son los comportamientos **registrados en las ejecuciones exploratorias**. El script informa la salida real de cada nueva ejecución; errores numéricos específicos pueden cambiar con versiones de R/DESeq2. La tabla histórica no sustituye al `resumen_A_G.csv` que produzca una reproducción.

La ruta `resultados/` está excluida del repositorio por `.gitignore`; se genera al ejecutar los scripts y no se confunde con los resultados publicados en los documentos.

## 4. Interpretación de conjunto

La variación observada se investigó a **dos niveles distintos**: la reparación de los FASTQ cambió la cuantificación de entrada; las decisiones de modelado de dispersión y de incorporación de recuentos alteraron la inferencia estadística. Los resultados A–G describen **la sensibilidad metodológica de este conjunto de datos**, no una selección de la variante con más genes ni evidencia causal de obesidad.
