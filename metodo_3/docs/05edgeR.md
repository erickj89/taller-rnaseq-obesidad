# 5. Expresión diferencial con edgeR

## Objetivo
Importar a nivel de gen las cuantificaciones obtenidas con **Salmon** (`quant.sf`) a partir de las lecturas recortadas en modo pareado y evaluar la expresión diferencial entre los grupos **Obeso1** ($n = 2$) y **Normopeso** ($n = 3$) sobre el panel dirigido de **37 genes** (706 transcritos de referencia) mediante **`tximport`** y **`edgeR`** con normalización **TMM** y modelado lineal generalizado quasi-verosímil (*Quasi-Likelihood*)[cite: 2, 3, 4].

## Datos de entrada y diseño experimental
* **Muestras y grupos:**
  * **`Obeso1` ($n = 2$):** `AbrahamSimpson` y `HomerSimpson`
  * **`Normopeso` ($n = 3$):** `BartSimpson`, `LisaSimpson` y `MaggieSimpson`
* **Cuantificación previa:** archivos `quant.sf` generados en modo pareado con **Salmon** (`-l A` e índice `k31` sobre `Referencia.fasta`, 706 transcritos), obteniendo abundancias (`TPM`) y conteos estimados (`NumReads`)
* **Anotación transcripto-gen (`Transcrito_a_Gen.tsv`):** importada sin fila de cabecera (`header = FALSE`) y limpiando los sufijos de versión de los identificadores (`sub("\\..*", ...)`) junto con `ignoreTxVersion = TRUE` en `tximport` para garantizar el emparejamiento con `quant.sf`[cite: 2, 3, 5]

## Flujo metodológico en R (`tximport` y `edgeR`)
1. **Agregación génica (`tximport`):** se resumen las estimaciones de los 706 transcritos a una matriz a nivel de gen (37 genes × 5 muestras) con `countsFromAbundance = "lengthScaledTPM"` para corregir por longitud efectiva de transcrito.
2. **Construcción del `DGEList` y filtrado:** se crea el objeto `DGEList` con la matriz agregada y la agrupación experimental (`Obeso1` frente a `Normopeso`), filtrando los genes de baja expresión mediante `filterByExpr`.
3. **Normalización TMM:** se calculan los factores de normalización mediante **TMM** (*Trimmed Mean of M-values*) para ajustar las diferencias de composición entre librerías.
4. **Ajuste y contraste estadístico:** se ajusta un modelo lineal generalizado quasi-verosímil (`glmQLFit`) y se evalúa el contraste entre grupos con `glmQLFTest`, aplicando corrección por múltiples pruebas (`FDR`) y los umbrales de **`FDR < 0,05`** y **`|log2FC| > 0,58`** (equivalente a un cambio mínimo de $1,5\times$)[cite: 2, 4].

## Resultados estadísticos

### 1. Tamaños de librería y factores de normalización TMM
Los tamaños de librería y factores TMM obtenidos tras el filtrado y la normalización son los siguientes:

| Muestra | Grupo | `lib.size` | `norm.factors` |
|---|---|---|---|
| `AbrahamSimpson` | `Obeso1` | 1298,997 | 0,9707905 |
| `BartSimpson` | `Normopeso` | 1313,002 | 0,9903932 |
| `HomerSimpson` | `Obeso1` | 1298,002 | 1,0437788 |
| `LisaSimpson` | `Normopeso` | 1298,005 | 1,0318892 |
| `MaggieSimpson` | `Normopeso` | 1298,997 | 0,9656623 |

* Los tamaños de librería se sitúan entre `1298,002` y `1313,002`, con una profundidad homogénea entre las cinco muestras.
* Los factores de normalización TMM oscilan entre `0,9656623` (`MaggieSimpson`) y `1,0437788` (`HomerSimpson`), próximos a la unidad y sin sesgos pronunciados entre grupos.

### 2. Genes diferencialmente expresados (`FDR < 0,05` y `|log2FC| > 0,58`)
Con el contraste `glmQLFTest` y los umbrales **`FDR < 0,05`** y **`|log2FC| > 0,58`**, se confirman **7 genes diferencialmente expresados** en `Obeso1` frente a `Normopeso` (**2 sobreexpresados**: `LEPR` y `PCSK1`; **5 infraexpresados**: `NTRK2`, `LEP`, `BDNF`, `CADM2` y `MC4R`)[cite: 4].

| Gen | Sentido en `Obeso1` | `logFC` | `logCPM` | `F` | `PValue` | `FDR` |
|---|---|---|---|---|---|---|
| `NTRK2` | Infraexpresado | -2,6319 | 14,4967 | 99,8263 | 0,0002 | 0,0065 |
| `PCSK1` | Sobreexpresado | 0,9180 | 15,3126 | 54,6338 | 0,0007 | 0,0097 |
| `LEP` | Infraexpresado | -1,6394 | 15,2410 | 43,9468 | 0,0012 | 0,0097 |
| `BDNF` | Infraexpresado | -0,7517 | 15,0987 | 43,1112 | 0,0012 | 0,0097 |
| `CADM2` | Infraexpresado | -0,8078 | 15,0713 | 41,9765 | 0,0013 | 0,0097 |
| `LEPR` | Sobreexpresado | 2,3035 | 15,0254 | 23,9553 | 0,0045 | 0,0278 |
| `MC4R` | Infraexpresado | -1,9982 | 13,7680 | 16,5533 | 0,0098 | 0,0452 |

* **Mayor descenso relativo (`logFC`):** destacan `NTRK2` (`-2,6319`, `FDR = 0,0065`), `MC4R` (`-1,9982`, `FDR = 0,0452`) y `LEP` (`-1,6394`, `FDR = 0,0097`), junto con reducciones significativas en `CADM2` (`-0,8078`) y `BDNF` (`-0,7517`).
* **Genes sobreexpresados:** `LEPR` presenta el mayor incremento positivo (`logFC = 2,3035`, `FDR = 0,0278`) y `PCSK1` muestra un aumento moderado (`logFC = 0,9180`, `FDR = 0,0097`).

Las gráficas diagnósticas (`MDS`, `MA`, `Volcano` y `Heatmap`), la interpretación biológica y las limitaciones del estudio se desarrollan en el apartado final de visualizaciones e interpretación biológica.

