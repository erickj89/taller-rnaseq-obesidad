library(DESeq2)

setwd("~/taller-rnaseq-obesidad")

# Recuperar tximport corregido
txi <- readRDS("resultados/tximport_corregido/txi.rds")

# Definir los grupos
datos <- data.frame(
  grupo = factor(
    c("Obeso1", "Obeso1", "Normopeso", "Normopeso", "Normopeso"),
    levels = c("Normopeso", "Obeso1")
  ),
  row.names = colnames(txi$counts)
)

# Crear objeto DESeq2
dds_corregido <- DESeqDataSetFromTximport(
  txi,
  colData = datos,
  design = ~ grupo
)

# Ejecutar DESeq2 con fitType = "mean"
# Se utiliza porque el ajuste predeterminado produjo un error en locfit.
dds_corregido <- DESeq(dds_corregido, fitType = "mean")

res_corregido <- results(
  dds_corregido,
  contrast = c("grupo", "Obeso1", "Normopeso")
)

summary(res_corregido)
sum(res_corregido$padj < 0.05, na.rm = TRUE)
head(res_corregido[order(res_corregido$padj), ])

txi_original <- readRDS("resultados/tximport/txi.rds")

dds_original <- DESeqDataSetFromTximport(
  txi_original,
  colData = datos,
  design = ~ grupo
)

dds_original <- DESeq(dds_original, fitType = "mean")

res_original <- results(
  dds_original,
  contrast = c("grupo", "Obeso1", "Normopeso")
)

sum(res_original$padj < 0.05, na.rm = TRUE)

res_original[which(res_original$padj < 0.05), ]

genes <- c("LEP", "LEPR", "MC4R", "NTRK2")

data.frame(
  original = res_original[genes, "padj"],
  corregido = res_corregido[genes, "padj"],
  row.names = genes
)

# Crear carpeta
dir.create("resultados/deseq2_corregido", showWarnings = FALSE)

# Guardar análisis
saveRDS(dds_corregido, "resultados/deseq2_corregido/dds.rds")
saveRDS(res_corregido, "resultados/deseq2_corregido/res.rds")

# Guardar resultados estadísticos
write.csv(as.data.frame(res_corregido),
          "resultados/deseq2_corregido/expresion_diferencial.csv")

# Verificar
list.files("resultados/deseq2_corregido")