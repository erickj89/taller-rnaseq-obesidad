library(DESeq2)
library(ggplot2)

setwd("~/taller-rnaseq-obesidad")

# Cargar resultados corregidos
res <- readRDS("resultados/deseq2_corregido/res.rds")

# Preparar datos
datos <- as.data.frame(res)
datos$gen <- rownames(datos)
datos$significativo <- !is.na(datos$padj) & datos$padj < 0.05

# Crear volcano plot
grafico <- ggplot(datos, aes(x = log2FoldChange,
                             y = -log10(padj),
                             color = significativo)) +
  geom_point(size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text(data = subset(datos, significativo),
            aes(label = gen), vjust = -0.7,
            show.legend = FALSE) +
  labs(title = "Obeso 1 vs. Normopeso (corregido)",
       x = "log2 Fold Change",
       y = "-log10(padj)") +
  theme_minimal()

# Mostrar gráfico
print(grafico)

# Guardar gráfico
ggsave("docs/figuras/volcano_corregido.png",
       plot = grafico, width = 8, height = 6, dpi = 300)

# Heatmap

# Recuperar DESeq2 corregido
dds <- readRDS("resultados/deseq2_corregido/dds.rds")

# Seleccionar genes significativos
genes <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]

# Obtener expresión normalizada
matriz <- log2(counts(dds, normalized = TRUE)[genes, , drop = FALSE] + 1)

# Estandarizar por gen
matriz <- t(scale(t(matriz)))

# Preparar datos
tabla <- as.data.frame(as.table(matriz))
colnames(tabla) <- c("Gen", "Muestra", "Expresion")

# Crear heatmap
heatmap <- ggplot(tabla, aes(x = Muestra, y = Gen, fill = Expresion)) +
  geom_tile(color = "white") +
  labs(title = "Expresión génica corregida: Obeso 1 vs. Normopeso",
       fill = "Expresión\nrelativa") +
  theme_minimal()

print(heatmap)

# Guardar heatmap
ggsave("docs/figuras/heatmap_corregido.png",
       plot = heatmap, width = 8, height = 4, dpi = 300)

# Obtener recuentos normalizados
tabla_expresion <- round(
  counts(dds, normalized = TRUE)[genes, , drop = FALSE], 2
)

# Mostrar resultados
tabla_expresion

# Guardar tabla
write.csv(tabla_expresion,
          "resultados/deseq2_corregido/tabla_expresion.csv")
