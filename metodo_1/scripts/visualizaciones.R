library(DESeq2)
library(ggplot2)

setwd("~/taller-rnaseq-obesidad")

# Recuperar resultados
dds <- readRDS("resultados/deseq2/dds.rds")
res <- results(dds, contrast = c("grupo", "Obeso1", "Normopeso"))

# Preparar datos
datos <- as.data.frame(res)
datos$gen <- rownames(datos)
datos$significativo <- !is.na(datos$padj) & datos$padj < 0.05

# Crear volcano plot
ggplot(datos, aes(x = log2FoldChange,
                  y = -log10(padj),
                  color = significativo)) +
  geom_point(size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text(data = subset(datos, significativo),
            aes(label = gen), vjust = -0.7,
            show.legend = FALSE) +
  labs(title = "Obeso 1 vs. Normopeso",
       x = "log2 Fold Change",
       y = "-log10(padj)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Crear carpeta para las figuras
dir.create("docs/figuras", recursive = TRUE, showWarnings = FALSE)

# Guardar volcano plot
ggsave("docs/figuras/volcano_obeso1_normopeso.png",
       width = 8, height = 6, dpi = 300)

# Seleccionar genes significativos
genes <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]

# Obtener recuentos normalizados
matriz <- log2(counts(dds, normalized = TRUE)[genes, ] + 1)

# Estandarizar la expresión por gen
matriz <- t(scale(t(matriz)))

# Preparar datos para ggplot2
tabla <- as.data.frame(as.table(matriz))
colnames(tabla) <- c("Gen", "Muestra", "Expresion")

# Crear heatmap
ggplot(tabla, aes(x = Muestra, y = Gen, fill = Expresion)) +
  geom_tile(color = "white") +
  labs(title = "Expresión génica: Obeso 1 vs. Normopeso",
       fill = "Expresión\nrelativa") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Guardar heatmap
ggsave("docs/figuras/heatmap_obeso1_normopeso.png",
       width = 8, height = 4, dpi = 300)

# Obtener expresión normalizada de los genes significativos
tabla_expresion <- round(
  counts(dds, normalized = TRUE)[genes, , drop = FALSE], 2
)

# Mostrar tabla
tabla_expresion

# Guardar resultados localmente
write.csv(tabla_expresion,
          "resultados/deseq2/tabla_expresion.csv")
