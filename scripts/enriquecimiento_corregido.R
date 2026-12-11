library(gprofiler2)

setwd("~/taller-rnaseq-obesidad")

# Recuperar resultados corregidos
res <- readRDS("resultados/deseq2_corregido/res.rds")

# Seleccionar genes significativos
genes <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]

# Enriquecimiento funcional
enri_corregido <- gost(
  query = genes,
  organism = "hsapiens",
  custom_bg = rownames(res),
  sources = c("GO:BP", "REAC"),
  correction_method = "fdr",
  significant = FALSE
)

# Verificar resultados
if (is.null(enri_corregido) || is.null(enri_corregido$result) ||
    nrow(enri_corregido$result) == 0) {
  print("No se encontraron términos")
} else {
  print(head(enri_corregido$result[, c("source", "term_name", "p_value")]))
  print(sum(enri_corregido$result$p_value < 0.05))
}

# Crear carpeta
dir.create("resultados/enriquecimiento_corregido",
           showWarnings = FALSE)

# Guardar análisis
saveRDS(enri_corregido,
        "resultados/enriquecimiento_corregido/enriquecimiento.rds")

# Guardar tabla
write.csv(
  enri_corregido$result[, c("source", "term_id", "term_name", "p_value")],
  "resultados/enriquecimiento_corregido/tabla_enriquecimiento.csv",
  row.names = FALSE
)

# Verificar
list.files("resultados/enriquecimiento_corregido")
