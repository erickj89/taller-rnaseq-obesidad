library(DESeq2)

setwd("~/taller-rnaseq-obesidad")

# 1. Recuperar los resultados de tximport
txi <- readRDS("resultados/tximport/txi.rds")

# 2. Definir los grupos
datos <- data.frame(
  grupo = factor(
    c("Obeso1", "Obeso1", "Normopeso", "Normopeso", "Normopeso"),
    levels = c("Normopeso", "Obeso1")
  ),
  row.names = colnames(txi$counts)
)

# 3. Preparar el análisis
dds <- DESeqDataSetFromTximport(
  txi,
  colData = datos,
  design = ~ grupo
)

# 4. Normalización y expresión diferencial
dds <- DESeq(dds)

# 5. Obtener resultados: Obeso1 frente a Normopeso
res <- results(dds, contrast = c("grupo", "Obeso1", "Normopeso"))

# 6. Verificar los resultados
summary(res)
head(res[order(res$padj), ])

# Crear carpeta
dir.create("resultados/deseq2", showWarnings = FALSE)

# Guardar análisis completo
saveRDS(dds, "resultados/deseq2/dds.rds")

# Guardar resultados de expresión diferencial
write.csv(as.data.frame(res),
          "resultados/deseq2/expresion_diferencial.csv")

# Guardar recuentos normalizados
write.csv(counts(dds, normalized = TRUE),
          "resultados/deseq2/recuentos_normalizados.csv")

# Verificar
sum(res$padj < 0.05, na.rm = TRUE)
list.files("resultados/deseq2")
