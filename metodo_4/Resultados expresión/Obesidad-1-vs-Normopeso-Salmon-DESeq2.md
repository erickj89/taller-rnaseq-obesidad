Análisis de expresión génica diferencial: Salmon-Tximport-DESeq2
================
Iván Monge Lobo
15/12/2026

- [Introducción y objetivo](#introducción-y-objetivo)
- [Carga de librerías](#carga-de-librerías)
- [Importación de conteos (Salmon +
  tximport)](#importación-de-conteos-salmon--tximport)
- [Diseño experimental y DESeq2](#diseño-experimental-y-deseq2)
- [Transformación VST y Análisis de componentes principales
  (PCA)](#transformación-vst-y-análisis-de-componentes-principales-pca)
- [Resultados de expresión
  diferencial](#resultados-de-expresión-diferencial)
  - [Histograma de p-valores](#histograma-de-p-valores)
  - [Tabla de resultados y DEGs](#tabla-de-resultados-y-degs)
  - [Top 10 genes](#top-10-genes)
- [Visualización de resultados](#visualización-de-resultados)
  - [MA plot](#ma-plot)
  - [Volcano plot con DEGs
    coloreados](#volcano-plot-con-degs-coloreados)
  - [Heatmap de DEGs](#heatmap-de-degs)
- [Conteos normalizados por persona y
  gen](#conteos-normalizados-por-persona-y-gen)
- [Interpretación biológica y limitaciones del
  estudio](#interpretación-biológica-y-limitaciones-del-estudio)
  - [Interpretación biológica](#interpretación-biológica)
  - [Limitaciones](#limitaciones)
- [Información de sesión](#información-de-sesión)

# Introducción y objetivo

El RNA-seq permite medir la expresión de estos genes y compararla entre
grupos de individuos, y el análisis de expresión diferencial identifica
cuáles cambian de forma significativa.

La actividad usa datos simulados: archivos FASTQ de 8 personajes de Los
Simpson, generados artificialmente para modelar diferencias genéticas
relacionadas con la obesidad. El análisis se centra en un panel de 37
genes asociados a la obesidad, comparando Obeso1 (Abraham y Homer; n=2)
frente a Normopeso (Bart, Lisa y Maggie; n=3).

El objetivo es identificar qué genes relacionados con la obesidad están
más o menos expresados en Obeso1 respecto a Normopeso, y valorar si los
resultados apoyan su papel en el fenotipo.

Las lecturas se cuantificaron con Salmon y se agruparon por gen con
tximport, y los datos se normalizaron y se revisó su calidad con un PCA.
Después se usó DESeq2 para detectar los genes diferencialmente
expresados (padj \< 0.05 y \|log2FC\| \> 0.58). Los resultados se
visualizaron con MA plot, volcano plot y heatmap, y se elaboró una tabla
de expresión por persona y gen.

# Carga de librerías

Instalación (solo la primera vez, ejecutar manualmente):

``` r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("tximport", "DESeq2", "EnhancedVolcano"))
install.packages(c("ggplot2", "pheatmap", "ggrepel"))
```

``` r
library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(EnhancedVolcano)
library(tidyr)
dir.create("RExpresion", showWarnings = FALSE)
```

# Importación de conteos (Salmon + tximport)

Salmon cuantifica por transcrito ofrecienco un archivo de salida
quant.sf; `tx2gene` asigna cada transcrito a su gen.

``` r
muestras <- c("AbrahamSimpson","HomerSimpson","BartSimpson","LisaSimpson","MaggieSimpson")
files <- file.path("salmon", muestras, "quant.sf")
names(files) <- muestras

tx2gene <- read.delim("Transcrito_a_Gen.tsv", header = FALSE, col.names = c("tx","gene"))

# Añadir ignoreTxVersion = TRUE si no coinciden las versiones
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
```

# Diseño experimental y DESeq2

``` r
coldata <- data.frame(
  condicion = factor(c("Obeso1","Obeso1","Normopeso","Normopeso","Normopeso"),
                     levels = c("Normopeso","Obeso1")),
  row.names = muestras)

dds <- DESeqDataSetFromTximport(txi, coldata, ~ condicion)
dds <- DESeq(dds)
```

# Transformación VST y Análisis de componentes principales (PCA)

El PCA separa las muestras por condición a lo largo de PC1, que explica
el 68% de la varianza. Abraham y Homer (Obeso1) quedan a la izquierda,
con valores negativos, y Maggie, Lisa y Bart (Normopeso) a la derecha,
con valores positivos. PC2 explica el 22.8% y refleja sobre todo la
variabilidad dentro de Normopeso: Maggie se separa de Lisa y Bart, que
son las muestras más parecidas entre sí.

``` r
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = "condicion", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data$name <- sub("Simpson$", "", pca_data$name)
pca_data
```

    ##                       PC1        PC2     group    name
    ## AbrahamSimpson -1.8103715  0.2880661    Obeso1 Abraham
    ## HomerSimpson   -1.1002099 -0.4555270    Obeso1   Homer
    ## BartSimpson     1.1379738 -0.5719175 Normopeso    Bart
    ## LisaSimpson     0.8773615 -0.5162481 Normopeso    Lisa
    ## MaggieSimpson   0.8952461  1.2556264 Normopeso  Maggie
    ##                condicion
    ## AbrahamSimpson    Obeso1
    ## HomerSimpson      Obeso1
    ## BartSimpson    Normopeso
    ## LisaSimpson    Normopeso
    ## MaggieSimpson  Normopeso

``` r
ggplot(pca_data, aes(PC1, PC2, colour = condicion, label = name)) +
  geom_point(size = 3.5) +
  geom_text_repel(size = 4, show.legend = FALSE, box.padding = 0.6) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  xlab(paste0("PC1: ", pct_var[1], "% varianza")) +
  ylab(paste0("PC2: ", pct_var[2], "% varianza")) + 
  ggtitle("PCA (VST, expresión génica por condición)") +
  theme_bw(base_size = 14)
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/pca-1.png" alt="" style="display: block; margin: auto;" />

# Resultados de expresión diferencial

El criterio utilizado es `padj < 0.05` y `|log2FC| > 0.58`. `alpha` es
la tasa máxima aceptable de falsos positivos (error tipo I).

``` r
res <- results(dds, contrast = c("condicion","Obeso1","Normopeso"), alpha = 0.05)
summary(res)
```

    ## 
    ## out of 37 with nonzero total read count
    ## adjusted p-value < 0.05
    ## LFC > 0 (up)       : 1, 2.7%
    ## LFC < 0 (down)     : 2, 5.4%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 0, 0%
    ## (mean count < 14)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
write.csv(as.data.frame(res), "DE_Obeso1_vs_Normopeso.csv")
```

## Histograma de p-valores

El histograma muestra un pico cerca de 0 (6 genes con p \< 0.05), que
son las señales reales de expresión diferencial. El resto se reparte de
forma irregular, con otro pico hacia p ≈ 1. No es una distribución
uniforme limpia, porque hay pocos genes (unos 40) y muy poca muestra (n
= 2 frente a 3). Aun así, el pico en 0 respalda que hay genes realmente
diferenciales.

``` r
hist(res$pvalue[res$baseMean > 1], breaks = 20,
     main = "Distribución de p-valores", xlab = "p-valor")
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/histograma-1.png" alt="" style="display: block; margin: auto;" />

## Tabla de resultados y DEGs

Se identificaron 3 genes diferencialmente expresados (1 sobreexpresado y
2 infraexpresados en Obeso1) y no hubo genes con padj = NA.

``` r
res_df <- as.data.frame(res)
res_df$Gene <- rownames(res_df)
head(res_df)
```

    ##         baseMean log2FoldChange     lfcSE        stat    pvalue
    ## ADCY3   32.08994     0.19623228 0.2624767  0.74761779 0.4546907
    ## AGRP    32.00392     0.01937712 0.2613008  0.07415637 0.9408860
    ## ANKRD27 32.00076    -0.01215672 0.2612471 -0.04653344 0.9628851
    ## ANO4    32.14823     0.24859942 0.2633233  0.94408447 0.3451265
    ## BDNF    46.42802    -0.81330900 0.5425998 -1.49891150 0.1338966
    ## CADM1   32.00045    -0.01425522 0.2612410 -0.05456734 0.9564832
    ##              padj    Gene
    ## ADCY3   0.9728164   ADCY3
    ## AGRP    0.9728164    AGRP
    ## ANKRD27 0.9728164 ANKRD27
    ## ANO4    0.8513120    ANO4
    ## BDNF    0.4954174    BDNF
    ## CADM1   0.9728164   CADM1

``` r
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.58), ]
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up,
    "| infraexpresados:", n_down, "\n")
```

    ## DEGs totales: 3 | sobreexpresados: 1 | infraexpresados: 2

``` r
cat("Genes con padj = NA:", sum(is.na(res_df$padj)), "\n")
```

    ## Genes con padj = NA: 0

## Top 10 genes

``` r
res_ordered <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]
topN <- head(res_ordered, 10)
topN[, c("Gene","baseMean","log2FoldChange","padj")]
```

    ##        Gene baseMean log2FoldChange         padj
    ## NTRK2 NTRK2 32.25649     -2.2593643 5.901248e-08
    ## LEPR   LEPR 40.00051      3.0401786 4.502411e-06
    ## LEP     LEP 50.68140     -1.5536264 4.078329e-03
    ## SH2B1 SH2B1 56.43010      0.9808881 5.342377e-02
    ## PCSK1 PCSK1 52.05777      0.9566999 5.342377e-02
    ## MC4R   MC4R 17.01132     -1.8828779 6.744796e-02
    ## ROBO1 ROBO1 21.90715     -0.6610121 4.398658e-01
    ## CADM2 CADM2 46.52864     -0.8374939 4.937614e-01
    ## POMC   POMC 59.18064      0.6028351 4.937614e-01
    ## BDNF   BDNF 46.42802     -0.8133090 4.954174e-01

# Visualización de resultados

## MA plot

El MA plot muestra pocos genes. La mayoría son puntos grises cercanos a
log2FC = 0, dentro de las líneas de ±0.58, es decir, sin cambio
relevante entre Obeso1 y Normopeso.Solo hay 3 puntos azules, que son los
genes con padj \< 0.05: uno claramente sobreexpresado en Obeso1 (log2FC
≈ +3, media ≈ 40) y dos infraexpresados (≈ -2.2 con media ≈ 32, y ≈ -1.5
con media ≈ 50). Hay pocos genes y pocas réplicas (n = 2 frente a 3),
así que la potencia estadística es baja. Los pocos genes significativos
probablemente serán los que destaquen en el volcano plot y el heatmap.

``` r
plotMA(res, ylim = c(-4, 4), main = "MA plot: Obeso1 vs Normopeso")
abline(h = c(-0.58, 0.58), col = "red", lty = 2, lwd = 2)
abline(h = 0, col = "grey40", lty = 1)
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/maplot-1.png" alt="" style="display: block; margin: auto;" />

## Volcano plot con DEGs coloreados

El volcano plot muestra 3 DEGs que superan padj \< 0.05 y \|log2FC\| \>
0.58. LEPR está sobreexpresado en Obeso1 (log2FC ≈ +3, -log10(padj) ≈
5.3). NTRK2 (≈ -2.2, el más significativo, ≈ 7.2) y LEP (≈ -1.5, ≈ 2.4)
están infraexpresados. El resto de genes (grises) se agrupa cerca de
log2FC = 0 y de -log10(padj) = 0, sin diferencias relevantes. MC4R
(log2FC ≈ -1.9), PCSK1 y SH2B1 (≈ +1) tienen cambios apreciables, pero
se quedan justo por debajo del umbral de padj = 0.05. Estos resultados
coinciden con los 3 puntos azules del MA plot. Que LEP y LEPR, genes de
la vía de la leptina, aparezcan alterados es coherente con un panel
dirigido a obesidad. Con n = 2 frente a 3, conviene interpretarlos con
cautela.

``` r
vol <- res_df[!is.na(res_df$padj), ]
vol$Gene <- rownames(vol)
vol$categoria <- "NS"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange >  0.58] <- "Up"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange < -0.58] <- "Down"

ggplot(vol, aes(log2FoldChange, -log10(padj), colour = categoria, label = Gene)) +
  geom_point(alpha = 0.8, size = 3) +
  geom_text_repel(data = subset(vol, padj < 0.1),
                  size = 4.5, show.legend = FALSE, max.overlaps = Inf) +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  scale_colour_manual(values = c(Down = "blue", NS = "grey70", Up = "red"),
                      breaks = c("Up","Down","NS"),
                      labels = c("Mayor en Obeso1","Menor en Obeso1","No significativo")) +
  labs(title = "Obeso1 vs Normopeso",
       subtitle = "Umbrales: padj < 0.05 y |log2FC| > 0.58 (Obeso1 n = 2, Normopeso n = 3)",
       x = "log2 FC (Obeso1 / Normopeso)", y = "-log10(padj)", colour = "Expresión") +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        legend.position = "right")
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/volcano2-1.png" alt="" style="display: block; margin: auto;" />

## Heatmap de DEGs

El heatmap muestra 3 DEGs (LEPR, LEP y NTRK2) en 5 muestras. El
clustering de columnas separa las dos condiciones: Bart, Lisa y Maggie
(Normopeso) por un lado, y Abraham y Homer (Obeso1) por otro. LEPR está
sobreexpresado en Obeso1, y LEP y NTRK2 siguen el patrón contrario están
infraexpresados en Obeso1.

``` r
mat_deg <- t(scale(t(assay(vsd)[deg$Gene, ])))
mat_deg <- mat_deg[complete.cases(mat_deg), ]   # elimina genes sin varianza

colnames(mat_deg) <- sub("Simpson$", "", colnames(mat_deg))
anot <- as.data.frame(colData(dds)["condicion"])
rownames(anot) <- sub("Simpson$", "", rownames(anot))

pheatmap(mat_deg,
         show_rownames = TRUE, fontsize_row = 10,
         annotation_col = anot,
         color = colorRampPalette(c("blue","white","red"))(50),
         cellwidth = 50, cellheight = 40,
         main = "DEGs: Obeso1 vs Normopeso")
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/heatmap-1.png" alt="" style="display: block; margin: auto;" />

# Conteos normalizados por persona y gen

LEPR está más expresado en Obeso1, con conteos normalizados de 109
(Abraham) y 60 (Homer) frente a 6, 12 y 15 en Normopeso (Bart, Lisa y
Maggie). NTRK2 y LEP están menos expresados en Obeso1. NTRK2 pasa de
44–52 en Normopeso a 7 y 12 en Obeso1. LEP pasa de 67–70 en Normopeso a
16 y 31 en Obeso1. El gráfico confirma los resultados del volcano plot.

``` r
# 1. Genes a representar (los 3 DEGs), ordenados: primero el que sube en Obeso1
genes    <- c("LEPR", "NTRK2", "LEP")
# Orden de las columnas: primero Obeso1, luego Normopeso
personas <- c("Abraham", "Homer", "Bart", "Lisa", "Maggie")

# 2. Matriz de conteos normalizados (filas = genes, columnas = personas)
conteos_norm <- counts(dds, normalized = TRUE)
colnames(conteos_norm) <- sub("Simpson$", "", colnames(conteos_norm))
mat <- conteos_norm[genes, personas]

# 3. Anotación de columnas: grupo al que pertenece cada persona
anot_col <- data.frame(
  Grupo = factor(c("Obeso1", "Obeso1", "Normopeso", "Normopeso", "Normopeso"),
                 levels = c("Obeso1", "Normopeso")),
  row.names = personas)

# 4. Anotación de filas: dirección del cambio según el log2FC
#    (log2FC > 0 -> sube en Obeso1; log2FC < 0 -> baja en Obeso1)
lfc <- res_df[genes, "log2FoldChange"]
anot_row <- data.frame(
  Cambio = factor(ifelse(lfc > 0, "Sube en Obeso1", "Baja en Obeso1"),
                  levels = c("Sube en Obeso1", "Baja en Obeso1")),
  row.names = genes)

# 5. Colores de las barras de anotación (grupo y cambio)
colores <- list(
  Grupo  = c(Obeso1 = "#C0392B", Normopeso = "#2E86C1"),
  Cambio = c("Sube en Obeso1" = "#E6B0AA", "Baja en Obeso1" = "#AED6F1"))

# 6. Heatmap
pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE,    
         annotation_col = anot_col,                     
         annotation_row = anot_row,                     
         annotation_colors = colores,                   
         display_numbers = TRUE, number_format = "%.0f",
         number_color = "black", fontsize_number = 12,  
         fontsize = 11,                                 
         gaps_col = 2,                                  
         gaps_row = 1,                                  
         color = colorRampPalette(c("white", "#4a9fd0"))(50),  
         border_color = "white",                        
         cellwidth = 45, cellheight = 35,               # tamaño de cada celda en puntos
         main = "Conteos normalizados por persona y gen (DESeq2)")
```

<img src="Actividad-Obesidad-1-vs-Normopeso-Salmon-DESeq2-prueba_files/figure-gfm/pheatmap_conteos-1.png" alt="" style="display: block; margin: auto;" />

# Interpretación biológica y limitaciones del estudio

## Interpretación biológica

El análisis identifica 3 DEGs entre Obeso1 y Normopeso: *LEPR* (receptor
de leptina), *LEP* (leptina) y *NTRK2* (receptor neurotrófico tirosina
quinasa 2, TrkB)” Los tres están relacionados con la regulación del
balance energético por lo que resulta coherente que haya diferencias de
expresión génica entre ambos grupos.

- **LEPR** y **LEP**: la leptina actúa sobre su receptor en el
  hipotálamo para reducir el apetito. En la obesidad suele haber
  resistencia a la leptina con niveles elevados, por lo que la menor
  expresión de LEP en Obeso1 podría deberse a un mecanismo de
  compensación.

- **NTRK2 (TrkB)**: es el receptor de BDNF (neurotrofina), y su
  reducción se asocia con hiperfagia y obesidad. Esto es coherente con
  su menor expresión en Obeso1.

## Limitaciones

- **Muestra muy pequeña (n = 2 frente a 3):** hay baja potencia
  estadística y los resultados son poco replicables.
- **Panel reducido de genes:** no permite análisis de enriquecimiento
  funcional.

# Información de sesión

``` r
sessionInfo()
```

    ## R version 4.6.2 (2026-10-29 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=Spanish_Spain.utf8 
    ## [2] LC_CTYPE=Spanish_Spain.utf8   
    ## [3] LC_MONETARY=Spanish_Spain.utf8
    ## [4] LC_NUMERIC=C                  
    ## [5] LC_TIME=Spanish_Spain.utf8    
    ## 
    ## time zone: Europe/Madrid
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets 
    ## [7] methods   base     
    ## 
    ## other attached packages:
    ##  [1] tidyr_1.3.2                 EnhancedVolcano_1.30.0     
    ##  [3] ggrepel_0.9.8               pheatmap_1.0.13            
    ##  [5] ggplot2_4.0.5               DESeq2_1.52.0              
    ##  [7] SummarizedExperiment_1.42.0 Biobase_2.72.0             
    ##  [9] MatrixGenerics_1.24.0       matrixStats_1.5.0          
    ## [11] GenomicRanges_1.64.0        Seqinfo_1.2.0              
    ## [13] IRanges_2.46.0              S4Vectors_0.50.3           
    ## [15] BiocGenerics_0.58.1         generics_0.1.4             
    ## [17] tximport_1.40.0            
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6        xfun_0.63           lattice_0.23-1     
    ##  [4] tzdb_0.5.0          vctrs_0.7.4         tools_4.6.2        
    ##  [7] parallel_4.6.2      tibble_3.3.1        pkgconfig_2.0.3    
    ## [10] Matrix_1.7-6        RColorBrewer_1.1-3  S7_1.0.1           
    ## [13] lifecycle_1.0.5     compiler_4.6.2      farver_2.1.2       
    ## [16] codetools_0.2-20    htmltools_0.5.9     yaml_2.3.12        
    ## [19] pillar_1.11.1       crayon_1.5.3        rsconnect_1.12.1   
    ## [22] BiocParallel_1.46.0 DelayedArray_0.38.2 abind_1.4-8        
    ## [25] tidyselect_1.2.1    locfit_1.5-9.12     digest_0.6.39      
    ## [28] dplyr_1.2.1         purrr_1.2.2         labeling_0.4.3     
    ## [31] fastmap_1.2.0       grid_4.6.2          cli_3.6.6          
    ## [34] SparseArray_1.12.3  magrittr_2.0.5      S4Arrays_1.12.1    
    ## [37] readr_2.2.0         withr_3.0.3         scales_1.4.0       
    ## [40] bit64_4.8.6         rmarkdown_2.32      XVector_0.52.0     
    ## [43] bit_4.6.0           otel_0.3.0          hms_1.1.4          
    ## [46] evaluate_1.0.5      knitr_1.52          rlang_1.3.0        
    ## [49] Rcpp_1.1.2          glue_1.8.1          rstudioapi_0.19.0  
    ## [52] vroom_1.7.1         jsonlite_2.0.0      R6_2.6.1
