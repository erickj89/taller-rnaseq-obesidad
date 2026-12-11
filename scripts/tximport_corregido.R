library(tximport)

setwd("~/taller-rnaseq-obesidad")

# 1. Muestras
muestras <- c("AbrahamSimpson", "HomerSimpson",
              "BartSimpson", "LisaSimpson", "MaggieSimpson")

# 2. Nuevos resultados de Salmon
archivos <- file.path("resultados/salmon_corregido", muestras, "quant.sf")
names(archivos) <- muestras

# 3. Correspondencia transcrito-gen
tx2gene <- read.delim(
  "/home/erick-fernandez/Secuenciacion y omicas/Act_Grupal/mubio03_act2/TallerGrupal_Ficheros/Transcrito_a_Gen.tsv",
  header = FALSE,
  col.names = c("TXNAME", "GENEID")
)

# 4. Importar y agrupar por gen
txi_corregido <- tximport(archivos, type = "salmon", tx2gene = tx2gene)

# 5. Guardar sin sobrescribir resultados anteriores
dir.create("resultados/tximport_corregido", showWarnings = FALSE)
saveRDS(txi_corregido, "resultados/tximport_corregido/txi.rds")

# 6. Verificar
dim(txi_corregido$counts)
# head(txi_corregido$counts)