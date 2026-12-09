library(tximport)

setwd("~/taller-rnaseq-obesidad")

# 1. Definir muestras
muestras <- c("AbrahamSimpson", "HomerSimpson",
              "BartSimpson", "LisaSimpson", "MaggieSimpson")

# 2. Localizar resultados de Salmon
archivos <- file.path("resultados/salmon", muestras, "quant.sf")
names(archivos) <- muestras

# 3. Relacionar transcritos con genes
tx2gene <- read.delim(
  "/home/erick-fernandez/Secuenciacion y omicas/Act_Grupal/mubio03_act2/TallerGrupal_Ficheros/Transcrito_a_Gen.tsv",
  header = FALSE,
  col.names = c("TXNAME", "GENEID")
)

# 4. Importar y agrupar por gen
txi <- tximport(archivos, type = "salmon", tx2gene = tx2gene)

# 5. Verificar resultados
dim(txi$counts)
head(txi$counts)

# Crear carpeta de resultados
dir.create("resultados/tximport", showWarnings = FALSE)

# Guardar el objeto completo para DESeq2
saveRDS(txi, "resultados/tximport/txi.rds")

# Guardar la matriz de expresión génica
write.csv(txi$counts, "resultados/tximport/matriz_genes.csv")

# Verificar los archivos
list.files("resultados/tximport")