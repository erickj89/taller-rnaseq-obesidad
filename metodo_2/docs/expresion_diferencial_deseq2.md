# Expresión diferencial con DESeq2

[← Volver al README](../README.md)

## Objetivo

Identificar los genes cuya expresión difiere entre Obeso 1 y Normopeso a partir de la matriz de conteos (37 genes × 5 muestras).

El código completo, con explicaciones y resultados, está en [`scripts/analisis_DESeq2.Rmd`](../scripts/analisis_DESeq2.Rmd).

## 1. Diseño

* **Variable de grupo:** `Grupo` (Normopeso, Obeso1), creada a partir de la columna `Condition` de `Design.csv`.
* **Grupo de referencia:** Normopeso. Un log2FC positivo indica mayor expresión en Obeso 1.
* **Modelo:** `~ Grupo`.

```r
design$Grupo <- factor(ifelse(design$Condition == "Normopeso", "Normopeso", "Obeso1"),
                       levels = c("Normopeso", "Obeso1"))
dds <- DESeqDataSetFromMatrix(countData = counts, colData = design, design = ~ Grupo)
```

## 2. Normalización

DESeq2 calcula un factor de normalización por muestra (método de la mediana de cocientes).

```r
dds <- estimateSizeFactors(dds)
```

| Muestra | Grupo | Fragmentos | Factor de normalización |
|---|---|---|---|
| Abraham | Obeso 1 | 1.249 | 1,00 |
| Homer | Obeso 1 | 1.252 | 1,00 |
| Bart | Normopeso | 1.262 | 1,00 |
| Lisa | Normopeso | 1.253 | 1,00 |
| Maggie | Normopeso | 1.262 | 1,00 |

Los tamaños de librería difieren menos de un 1 % y los factores son 1,00 en todas las muestras: **la normalización apenas modifica los datos**, aunque se aplica igualmente por ser el procedimiento estándar.

## 3. Estimación de la dispersión

Con datos simulados, la variabilidad dentro de cada grupo es casi nula. El ajuste estándar de la curva de dispersión de DESeq2 falla con el mensaje:

```
all gene-wise dispersion estimates are within 2 orders of magnitude
from the minimum value, and so the standard curve fitting techniques will not work.
```

Siguiendo la recomendación del propio mensaje, se emplearon las **estimaciones de dispersión gen a gen** y la prueba de Wald:

```r
dds <- tryCatch(DESeq(dds), error = function(e) {
  d <- estimateDispersionsGeneEst(dds)
  dispersions(d) <- mcols(d)$dispGeneEst
  nbinomWaldTest(d)
})
res <- results(dds, contrast = c("Grupo", "Obeso1", "Normopeso"), alpha = 0.05)
```

## 4. Criterios de significación

Un gen se considera diferencialmente expresado si cumple los dos criterios a la vez:

* **p ajustado < 0,05** (corrección de Benjamini-Hochberg por las 37 pruebas).
* **|log2FC| > 0,58**, es decir, un cambio de al menos 1,5 veces.

Se eligió 0,58 en lugar del habitual 1 (cambio de 2 veces) porque la mayoría de los cambios observados son de ×1,75 (log2FC ≈ 0,8). Con un umbral de 1 solo pasarían LEPR y MC4R y se perderían siete genes con cambios claros y consistentes.

## 5. Resultados

Se identificaron **9 genes diferencialmente expresados** ([`resultados/tablas/genes_diferenciales.csv`](../resultados/tablas/genes_diferenciales.csv)):

| Gen | log2FC | Cambio (veces) | p ajustado | En Obeso 1 |
|---|---|---|---|---|
| LEPR | +1,57 | ×2,97 | 1,1 · 10⁻⁹ | Sube |
| MC4R | −1,74 | ×0,30 | 2,0 · 10⁻⁴ | Baja |
| SH2B1 | +0,82 | ×1,77 | 5,4 · 10⁻⁴ | Sube |
| PCSK1 | +0,81 | ×1,75 | 5,5 · 10⁻⁴ | Sube |
| BDNF | −0,81 | ×0,57 | 5,7 · 10⁻⁴ | Baja |
| CADM2 | −0,81 | ×0,57 | 5,7 · 10⁻⁴ | Baja |
| LEP | −0,81 | ×0,57 | 5,7 · 10⁻⁴ | Baja |
| NTRK2 | −0,81 | ×0,57 | 5,7 · 10⁻⁴ | Baja |
| POMC | +0,78 | ×1,72 | 5,7 · 10⁻⁴ | Sube |

* **LEPR** es el resultado más robusto, por la magnitud del cambio y su consistencia en todas las muestras.
* **MC4R** presenta la mayor reducción, pero con menor significación por sus bajos recuentos (8 en Obeso 1) y por la variabilidad dentro de Normopeso (Lisa: 16; Bart y Maggie: 32).
* **BDNF, CADM2, LEP y NTRK2** tienen resultados idénticos porque sus conteos son idénticos, un rastro de datos simulados.

## 6. Transformación para las figuras

La transformación VST también necesita la curva de dispersión, por lo que para las visualizaciones se usaron conteos normalizados transformados con **log2(n + 1)**:

```r
vsd <- normTransform(dds)
```

Ver [Visualizaciones](visualizaciones.md).

## Comparación con el Método 1

Las variantes del Método 1 que emplean **dispersiones individuales** identifican 9-10 genes significativos, en línea con los 9 genes obtenidos aquí con el mismo tipo de ajuste, a pesar de partir de una cuantificación distinta.
