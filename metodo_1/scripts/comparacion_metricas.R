# Registro ejecutable de las pruebas A-G realizadas con DESeq2.
# Contexto: cinco muestras simuladas, Obeso1 frente a Normopeso.
# Ejecutar desde la raíz del repositorio:
#   Rscript metodo_1/scripts/comparacion_metricas.R
# Las salidas se guardan en resultados/comparacion_metricas/ (excluido de Git).

suppressPackageStartupMessages(library(DESeq2))

entradas <- c(
  original = "resultados/tximport/txi.rds",
  corregido = "resultados/tximport_corregido/txi.rds"
)
faltantes <- entradas[!file.exists(entradas)]
if (length(faltantes) > 0) {
  stop("Faltan archivos RDS: ", paste(faltantes, collapse = ", "),
       ". Ejecutar primero metodo_1/scripts/tximport.R y metodo_1/scripts/tximport_corregido.R")
}

txi_original <- readRDS(entradas[["original"]])
txi_corregido <- readRDS(entradas[["corregido"]])

muestras_esperadas <- c("AbrahamSimpson", "HomerSimpson", "BartSimpson",
                       "LisaSimpson", "MaggieSimpson")
for (txi in list(txi_original, txi_corregido)) {
  if (!identical(colnames(txi$counts), muestras_esperadas)) {
    stop("Orden de columnas inesperado: ", paste(colnames(txi$counts), collapse = ", "))
  }
}

metadatos <- data.frame(
  grupo = factor(c("Obeso1", "Obeso1", "Normopeso", "Normopeso", "Normopeso"),
                 levels = c("Normopeso", "Obeso1")),
  row.names = muestras_esperadas
)

salida <- "resultados/comparacion_metricas"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)

# Cada etapa crea un objeto nuevo para evitar heredar estimaciones de otra prueba.
ejecutar <- function(etapa, txi, entrada = c("tximport", "recuentos"),
                     ajuste = c("predeterminado", "mean", "individual")) {
  entrada <- match.arg(entrada)
  ajuste <- match.arg(ajuste)
  cat("\n== ETAPA", etapa, "|", entrada, "|", ajuste, "==\n")

  tryCatch({
    if (entrada == "tximport") {
      dds <- DESeqDataSetFromTximport(txi, colData = metadatos, design = ~ grupo)
    } else {
      # Control a partir de recuentos directos, sin offsets de longitud tximport.
      dds <- DESeqDataSetFromMatrix(countData = round(txi$counts),
                                    colData = metadatos, design = ~ grupo)
    }

    if (ajuste == "predeterminado") {
      dds <- DESeq(dds)
    } else if (ajuste == "mean") {
      dds <- DESeq(dds, fitType = "mean")
    } else {
      # Mismo procedimiento de dispersión gen a gen conservado en
      # el registro exploratorio original recuperado de la sesión.
      dds <- estimateSizeFactors(dds)
      dds <- estimateDispersionsGeneEst(dds)
      dispersions(dds) <- mcols(dds)$dispGeneEst
      dds <- nbinomWaldTest(dds)
    }

    res <- results(dds, contrast = c("grupo", "Obeso1", "Normopeso"))
    genes <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]
    cat("Significativos (padj < 0.05):", length(genes), "\n")
    cat("Genes:", if (length(genes)) paste(genes, collapse = ", ") else "ninguno", "\n")

    write.csv(as.data.frame(res), file.path(salida, paste0(etapa, "_DESeq2.csv")))
    data.frame(etapa = etapa, entrada = entrada, ajuste = ajuste,
               estado = "OK", n_genes = length(genes),
               genes = paste(genes, collapse = "; "), observacion = "")
  }, error = function(e) {
    # Un error de ajuste NO es un resultado de cero genes.
    cat("ERROR:", conditionMessage(e), "\n")
    data.frame(etapa = etapa, entrada = entrada, ajuste = ajuste,
               estado = "ERROR", n_genes = NA_integer_, genes = "",
               observacion = conditionMessage(e))
  })
}

resumen <- rbind(
  ejecutar("A", txi_original, "tximport", "predeterminado"),
  ejecutar("B", txi_original, "tximport", "mean"),
  ejecutar("C", txi_corregido, "tximport", "predeterminado"),
  ejecutar("D", txi_corregido, "tximport", "mean"),
  ejecutar("E", txi_corregido, "recuentos", "mean"),
  ejecutar("F", txi_corregido, "recuentos", "individual"),
  ejecutar("G", txi_corregido, "tximport", "individual")
)

write.csv(resumen, file.path(salida, "resumen_A_G.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(salida, "sessionInfo.txt"))
print(resumen, row.names = FALSE)
