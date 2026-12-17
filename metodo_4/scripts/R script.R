#Instalación (solo la primera vez, ejecutar manualmente):
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("tximport", "DESeq2", "EnhancedVolcano"))
install.packages(c("ggplot2", "pheatmap", "ggrepel"))

#Cargar librerías
library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(EnhancedVolcano)
library(tidyr)
dir.create("RExpresion", showWarnings = FALSE)

# Importación de conteos (Salmon + tximport)
muestras <- c("AbrahamSimpson","HomerSimpson","BartSimpson","LisaSimpson","MaggieSimpson")
files <- file.path("salmon", muestras, "quant.sf")
names(files) <- muestras

tx2gene <- read.delim("Transcrito_a_Gen.tsv", header = FALSE, col.names = c("tx","gene"))

# Añadir ignoreTxVersion = TRUE si no coinciden las versiones
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

# Diseño experimental y DESeq2
coldata <- data.frame(
  condicion = factor(c("Obeso1","Obeso1","Normopeso","Normopeso","Normopeso"),
                     levels = c("Normopeso","Obeso1")),
  row.names = muestras)

dds <- DESeqDataSetFromTximport(txi, coldata, ~ condicion)
dds <- DESeq(dds)

# Transformación VST y Análisis de componentes principales (PCA)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = "condicion", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data$name <- sub("Simpson$", "", pca_data$name)
pca_data
ggplot(pca_data, aes(PC1, PC2, colour = condicion, label = name)) +
  geom_point(size = 3.5) +
  geom_text_repel(size = 4, show.legend = FALSE, box.padding = 0.6) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  xlab(paste0("PC1: ", pct_var[1], "% varianza")) +
  ylab(paste0("PC2: ", pct_var[2], "% varianza")) + 
  ggtitle("PCA (VST, expresión génica por condición)") +
  theme_bw(base_size = 14)

# Resultados de expresión diferencial
res <- results(dds, contrast = c("condicion","Obeso1","Normopeso"), alpha = 0.05)
summary(res)
write.csv(as.data.frame(res), "DE_Obeso1_vs_Normopeso.csv")

## Histograma de p-valores
hist(res$pvalue[res$baseMean > 1], breaks = 20,
     main = "Distribución de p-valores", xlab = "p-valor")

## Tabla de resultados y DEGs
res_df <- as.data.frame(res)
res_df$Gene <- rownames(res_df)
head(res_df)

deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.58), ]
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up,
    "| infraexpresados:", n_down, "\n")
cat("Genes con padj = NA:", sum(is.na(res_df$padj)), "\n")

## Top 10 genes
res_ordered <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]
topN <- head(res_ordered, 10)
topN[, c("Gene","baseMean","log2FoldChange","padj")]

# Visualización de resultados

## MA plot
plotMA(res, ylim = c(-4, 4), main = "MA plot: Obeso1 vs Normopeso")
abline(h = c(-0.58, 0.58), col = "red", lty = 2, lwd = 2)
abline(h = 0, col = "grey40", lty = 1)

## Volcano plot con DEGs coloreados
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

## Heatmap de DEGs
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

# Conteos normalizados por persona y gen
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
