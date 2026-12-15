# 5. Importación con tximpoort y normalización TMM

## Objetivo
Importar los archivos de cuantificación de abundancia producidos por Salmon (`quant.sf`) a nivel de transcrito (706 transcritos), agregarlos a nivel de gen (37 genes) ajustando por la longitud media del transcrito mediante el método `lengthScaledTPM` de **tximport**. Posteriormente, construir el objeto `DGEList`, filtrar genes no informativos mediante `filterByExpr()` y calcular los factores de normalización TMM en **edgeR** para corregir posibles sesgos en el tamaño de librería.

## Importación y agregación génica con tximport
Salmon cuantifica la expresión a nivel de isoforma o transcrito. Para trasladar estas abundancias al nivel de gen y considerar la variación en la longitud media de los transcritos entre muestras, se utiliza **tximport** configurado con la corrección `countsFromAbundance = "lengthScaledTPM"`.

