# 6. Visualizaciones e interpretación biológica

## Visualizaciones generadas
Las figuras generadas en R permiten contrastar tanto la estructura global de las muestras como el comportamiento individual de los genes evaluados en el panel de 37 candidatos:

### MDS Plot
La primera dimensión (`Dim 1`, con un 61 % de varianza explicada) separa de forma nítida las muestras del grupo `Obeso1` a la derecha frente a las del grupo `Normopeso` a la izquierda.

![MDS Plot edgeR](figuras/1_MDS_Plot_edgeR.png)

### MA Plot
Muestra la relación entre la abundancia media y el cambio de expresión (`logFC`), confirmando que los genes significativos no responden a un sesgo artificial por nivel de expresión.

![MA Plot edgeR](figuras/2_MA_Plot_edgeR.png)

### Volcano Plot
Combina magnitud del cambio (`logFC`) y significación estadística para destacar los 7 genes diferencialmente expresados bajo los umbrales fijados (`FDR < 0,05` y `|log2FC| > 0,58`).

![Volcano Plot edgeR](figuras/3_Volcano_Plot_edgeR.png)

### Heatmap
Evidencia una inversión clara del patrón transcripcional entre los grupos `Obeso1` y `Normopeso` a lo largo del panel analizado.

![Heatmap edgeR](figuras/4_Heatmap_edgeR.png)

### Tabla de conteos normalizados
Refleja las diferencias de expresión entre muestras y grupos en los conteos normalizados (por ejemplo, `LEPR` aumenta desde ~16–24 conteos en `Normopeso` hasta ~55–56 en `Obeso1`, mientras que `MC4R` desciende desde ~32 hasta ~8 conteos).

![Tabla Conteos Normalizados edgeR](figuras/5_Tabla_Conteos_Normalizados_edgeR.png)

## Interpretación biológica y fisiopatológica
El patrón de expresión diferencial observado en `Obeso1` frente a `Normopeso` apunta a una alteración coordinada del eje hipotalámico leptina-melanocortina y de la señalización neurotrófica:

* **Genes sobreexpresados (`LEPR` y `PCSK1`):** El aumento de `LEPR` (receptor hipotalámico de leptina) y `PCSK1` (proproteína convertasa tipo 1, implicada en el procesamiento de POMC) es compatible con un mecanismo compensatorio orientado a amplificar la recepción periférica y el procesamiento enzimático de señales anorexigénicas.
* **Genes infraexpresados (`MC4R`, `BDNF`, `NTRK2`, `LEP` y `CADM2`):** La caída de `MC4R` (receptor efector de saciedad), `LEP` (leptina), la pareja neurotrófica `BDNF` / `NTRK2` (ligando y receptor tirosina quinasa TrkB) y `CADM2` (asociada al IMC) sugiere un bloqueo en la vía efectora de la saciedad y una menor señalización neurotrófica y adipocitaria, favoreciendo un balance energético positivo.

## Contexto metodológico y limitaciones del estudio
* **Sensibilidad frente a `DESeq2`:** `edgeR` (`glmQLFTest`) confirma 7 genes frente a 9 reportados con `DESeq2`, dejando a `SH2B1` y `POMC` cerca del umbral estadístico, lo que refleja una moderación más conservadora de la dispersión cuando el número de réplicas es bajo.
* **Lecturas desemparejadas en genes simulados:** En cuatro genes sintéticos (`CNR1`, `GPR151`, `UBR2` y `KSR2`), ambas lecturas de un fragmento aparecen dentro del mismo archivo (`R1` o `R2`), por lo que el flujo estrictamente pareado (`PE`) filtra o descarta las lecturas sin contraparte en el archivo opuesto.
* **Alcance exploratorio y confusión experimental:** Al tratarse de un panel dirigido de 37 genes simulados con un tamaño muestral reducido ($n = 2$ en `Obeso1` frente a $n = 3$ en `Normopeso`) y confusión total con edad y sexo (varones adultos de 40 y 80 años en `Obeso1` frente a población infantil de 1 a 10 años en `Normopeso`), los resultados deben interpretarse de forma exploratoria y no como evidencia causal definitiva.nes adultos de 40 y 80 años en `Obeso1` frente a población infantil de 1 a 10 años en `Normopeso`), los resultados deben interpretarse de forma exploratoria y no como evidencia causal definitiva.
