install.packages("gprofiler2")

library(DESeq2)
library(gprofiler2)

setwd("~/taller-rnaseq-obesidad")

# Recuperar resultados
dds <- readRDS("resultados/deseq2/dds.rds")
res <- results(dds, contrast = c("grupo", "Obeso1", "Normopeso"))

# Genes significativos
genes <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]

# Enriquecimiento funcional
enri <- gost(
  query = genes,
  organism = "hsapiens",
  custom_bg = rownames(res),
  sources = c("GO:BP", "REAC"),
  correction_method = "fdr",
  significant = FALSE
)

# Verificar resultados
if (is.null(enri) || is.null(enri$result)) {
  print("No se encontraron términos asociados")
} else {
  print(head(enri$result[, c("source", "term_name", "p_value")]))
  print(sum(enri$result$p_value < 0.05))
}

# Crear carpeta
dir.create("resultados/enriquecimiento", showWarnings = FALSE)

# Guardar análisis completo
saveRDS(enri, "resultados/enriquecimiento/enriquecimiento.rds")

# Guardar tabla de resultados
write.csv(
  enri$result[, c("source", "term_id", "term_name", "p_value")],
  "resultados/enriquecimiento/tabla_enriquecimiento.csv",
  row.names = FALSE
)

# Verificar
list.files("resultados/enriquecimiento")