# =====================================================================
#  Interpretación funcional de los genes diferencialmente expresados
#  Obeso 1 frente a Normopeso · panel de 37 genes
#
#  - Enriquecimiento funcional: g:Profiler (GO:BP, KEGG, Reactome, WikiPathways)
#    y Enrichr (incl. DisGeNET y GWAS Catalog), frente al genoma y frente al panel.
#  - Enriquecimiento por dirección del cambio (genes ↑ y ↓ en Obeso 1 por separado).
#  - Red de interacciones proteína-proteína (STRING).
#  - Esquema de la vía leptina-melanocortina coloreado con el log2FC.
#
#  Entrada (ya en el repositorio):
#    metodo_2/resultados/tablas/genes_diferenciales.csv   (9 genes DE, DESeq2)
#    metodo_2/datos/matriz_conteos.tsv                    (universo: 37 genes)
#  Salida: interpretacion_funcional/resultados/{figuras,tablas}/
#
#  Uso: abrir el proyecto en la carpeta raíz del repositorio y ejecutar
#       source("interpretacion_funcional/scripts/enriquecimiento_string.R")
#  Requiere conexión a internet (g:Profiler, Enrichr y STRING son servicios web).
# =====================================================================

# ---- 0. CONFIGURACIÓN ------------------------------------------------------
params <- list(
  genes_file     = "metodo_2/resultados/tablas/genes_diferenciales.csv",
  counts_file    = "metodo_2/datos/matriz_conteos.tsv",
  run_enrichment = TRUE,   # g:Profiler
  run_enrichr    = TRUE,   # Enrichr
  run_string     = TRUE,   # STRING
  string_tsv     = ""      # alternativa sin conexión: TSV exportado desde string-db.org
)
padj_cut <- 0.05
lfc_cut  <- 0.58
principal <- "DESeq2, método 2"            # origen de la lista de genes (aparece en los subtítulos)

if (!file.exists(params$genes_file))
  stop("Ejecuta el script desde la carpeta raíz del repositorio (no encuentro ", params$genes_file, ").")
dir_out <- "interpretacion_funcional/resultados"
dir_fig <- file.path(dir_out, "figuras"); dir_tab <- file.path(dir_out, "tablas")
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_tab, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })
for (p in c("gprofiler2", "enrichR", "igraph", "gridExtra"))
  if (!requireNamespace(p, quietly = TRUE)) message("Falta el paquete ", p, ": install.packages(\"", p, "\")")

# ---- 1. ENTRADA ------------------------------------------------------------
counts <- as.matrix(read.delim(params$counts_file, row.names = 1, check.names = FALSE))   # solo para el universo
de <- read.csv(params$genes_file)
# Tabla con todos los genes del panel: los no DE quedan como "Sin cambio"
res_df <- data.frame(Gen = rownames(counts))
res_df$log2FC <- de$log2FoldChange[match(res_df$Gen, de$Gen)]
res_df$padj   <- de$padj[match(res_df$Gen, de$Gen)]
res_df$Resultado <- ifelse(is.na(res_df$log2FC), "Sin cambio",
                           ifelse(res_df$log2FC > 0, "Sube en Obeso1", "Baja en Obeso1"))
sig <- subset(res_df, Resultado != "Sin cambio")
cat(nrow(sig), "genes DE:", paste(sig$Gen, collapse = ", "), "\n")

# ---- 2. ESQUEMA DE LA VÍA ---------------------------------------------------------------
nodos <- data.frame(
  Gen = c("LEP", "LEPR", "SH2B1", "POMC", "PCSK1", "AGRP", "MC4R", "MRAP2", "ADCY3", "BDNF", "NTRK2", "CADM2"),
  x   = c(1.2,   4.0,    4.0,     7.0,    7.0,     7.0,    10.2,   10.2,    10.2,    13.2,   13.2,    13.2),
  y   = c(4.0,   4.0,    6.6,     4.6,    7.2,     1.6,    4.0,    6.6,     1.5,     5.8,    3.3,     1.4))
nodos <- cbind(nodos, res_df[match(nodos$Gen, res_df$Gen), c("log2FC", "padj", "Resultado")])
nodos$DE <- !is.na(nodos$Resultado) & nodos$Resultado != "Sin cambio"
nodos$fill <- ifelse(nodos$DE, nodos$log2FC, NA)
nodos$etiqueta <- ifelse(nodos$DE, sprintf("%s\n×%.2f", nodos$Gen, 2^nodos$log2FC),
                  ifelse(!is.na(nodos$log2FC) & abs(nodos$log2FC) > lfc_cut, sprintf("%s\n×%.2f (n.s.)", nodos$Gen, 2^nodos$log2FC), nodos$Gen))

aristas <- data.frame(
  de   = c("LEP", "SH2B1", "LEPR", "LEPR", "PCSK1", "POMC",  "AGRP", "MRAP2", "MC4R",  "MC4R", "BDNF"),
  a    = c("LEPR", "LEPR", "POMC", "AGRP", "POMC",  "MC4R",  "MC4R", "MC4R",  "ADCY3", "BDNF", "NTRK2"),
  tipo = c("Activa", "Potencia", "Activa", "Inhibe", "Procesa", "Activa", "Inhibe", "Potencia", "Activa", "Activa", "Activa"),
  texto = c("se une", "vía JAK2", "", "", "→ α-MSH", "α-MSH", "antagonista", "accesoria", "AMPc", "", "se une"))
# acortar cada arista para que empiece y acabe en el borde de la caja del gen (caja ≈ 0,8 × 0,55)
xy <- function(g) nodos[match(g, nodos$Gen), c("x", "y")]
p0 <- xy(aristas$de); p1 <- xy(aristas$a)
d  <- sqrt((p1$x - p0$x)^2 + (p1$y - p0$y)^2)
ux <- (p1$x - p0$x) / d; uy <- (p1$y - p0$y) / d
r_nodo <- 1 / sqrt((ux / .85)^2 + (uy / .6)^2)
aristas$x0 <- p0$x + ux * r_nodo; aristas$y0 <- p0$y + uy * r_nodo
aristas$x1 <- p1$x - ux * r_nodo; aristas$y1 <- p1$y - uy * r_nodo
aristas$xm <- (aristas$x0 + aristas$x1) / 2; aristas$ym <- (aristas$y0 + aristas$y1) / 2
inh <- subset(aristas, tipo == "Inhibe")   # barra perpendicular al final de las inhibiciones
inh_bar <- data.frame(x = inh$x1 - uy[aristas$tipo == "Inhibe"] * .25, xend = inh$x1 + uy[aristas$tipo == "Inhibe"] * .25,
                      y = inh$y1 + ux[aristas$tipo == "Inhibe"] * .25, yend = inh$y1 - ux[aristas$tipo == "Inhibe"] * .25)

zonas <- data.frame(xmin = c(0, 2.6, 8.6, 11.8), xmax = c(2.4, 8.4, 11.6, 14.6), ymin = 0, ymax = 8.4,
                    nombre = c("Tejido adiposo", "Núcleo arcuato\n(neuronas POMC / AgRP)",
                               "Núcleo paraventricular\n(MC4R)", "Señal efectora\n(saciedad)"))
lim_fc <- max(abs(nodos$log2FC), na.rm = TRUE)
p_via <- ggplot() +
  geom_rect(data = zonas, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "grey97", color = "grey85") +
  geom_text(data = zonas, aes(x = (xmin + xmax) / 2, y = ymax - .45, label = nombre), size = 3.4, color = "grey35", lineheight = .9) +
  geom_segment(data = subset(aristas, tipo != "Inhibe"), aes(x = x0, y = y0, xend = x1, yend = y1, linetype = tipo),
               arrow = arrow(length = unit(.22, "cm"), type = "closed"), color = "grey25", linewidth = .7, show.legend = FALSE) +
  geom_segment(data = inh, aes(x = x0, y = y0, xend = x1, yend = y1), color = "grey25", linewidth = .7) +
  geom_segment(data = inh_bar, aes(x = x, y = y, xend = xend, yend = yend), color = "grey25", linewidth = 1.1) +
  geom_label(data = subset(aristas, texto != ""), aes(x = xm, y = ym, label = texto),
             size = 2.9, label.size = 0, fill = "grey97", color = "grey30", label.padding = unit(.1, "lines")) +
  geom_label(data = nodos, aes(x, y, label = etiqueta, fill = fill),
             size = 3.9, fontface = "bold", label.padding = unit(.45, "lines"), lineheight = .9,
             label.r = unit(.3, "lines"), label.size = .6) +
  annotate("text", x = 13.2, y = 0.5, label = "locus GWAS de IMC;\nsin vínculo directo conocido",
           size = 2.7, color = "grey40", lineheight = .9) +
  scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0,
                       limits = c(-lim_fc, lim_fc), na.value = "grey88", name = "log2FC\nObeso 1 /\nNormopeso") +
  scale_linetype_manual(values = c(Activa = "solid", Potencia = "22", Procesa = "13")) +
  coord_cartesian(xlim = c(0, 14.6), ylim = c(0, 8.4), expand = FALSE) +
  labs(title = "Genes DE en el circuito leptina–melanocortina",
       subtitle = sprintf("Color: cambio en Obeso 1 (%s); gris: sin cambio significativo", principal),
       caption = "Flecha continua: activa · línea con barra: inhibe · discontinua: potencia / proteína accesoria · punteada: procesamiento.\nConexiones según la literatura, no inferidas de los datos. n.s.: cambio > 1,5 veces sin significación.") +
  theme_void(base_size = 12) +
  theme(legend.position = "right", plot.title = element_text(face = "bold"),
        plot.caption = element_text(color = "grey40"), plot.margin = margin(8, 8, 8, 8))
print(p_via)
ggsave(file.path(dir_fig, "Fig_Via_leptina_melanocortina.png"), p_via, width = 11, height = 6.3, dpi = 300, bg = "white")


# ---- 3. STRING ------------------------------------------------------------
if (isTRUE(params$run_string)) {
  net <- if (nzchar(params$string_tsv) && file.exists(params$string_tsv)) {
    read.delim(params$string_tsv, check.names = FALSE)
  } else tryCatch({
    url <- paste0("https://string-db.org/api/tsv/network?identifiers=", paste(rownames(counts), collapse = "%0d"),
                  "&species=9606&required_score=400&caller_identity=UNIR_actividad2")
    read.delim(url, check.names = FALSE)
  }, error = function(e) NULL)

  if (is.null(net) || !nrow(net)) {
    cat("STRING no disponible (sin conexión y sin string_tsv). Se omite este bloque.\n")
  } else {
    # admite el formato de la API (preferredName_A/B, score) y el de la web (#node1, node2, combined_score)
    names(net) <- sub("^#", "", names(net))
    if (!"preferredName_A" %in% names(net)) net <- data.frame(preferredName_A = net$node1, preferredName_B = net$node2, score = net$combined_score)
    ed <- unique(data.frame(A = pmin(net$preferredName_A, net$preferredName_B), B = pmax(net$preferredName_A, net$preferredName_B),
                            score = net$score))
    ed <- ed[ed$A %in% rownames(counts) & ed$B %in% rownames(counts), ]
    write.csv(ed, file.path(dir_tab, "10_string_interacciones.csv"), row.names = FALSE)
    solo_componente_principal <- TRUE   # FALSE = mostrar también las parejas sueltas (KSR2–CREBRF, GPR151–GPR75...)
    gn <- sort(unique(c(ed$A, ed$B)))
    if (requireNamespace("igraph", quietly = TRUE)) {
      g <- igraph::graph_from_data_frame(ed, vertices = gn, directed = FALSE)
      if (solo_componente_principal) {
        comp <- igraph::components(g)
        fuera <- names(comp$membership)[comp$membership != which.max(comp$csize)]
        if (length(fuera)) cat("Componentes pequeños no mostrados:", paste(fuera, collapse = ", "), "\n")
        g  <- igraph::induced_subgraph(g, names(comp$membership)[comp$membership == which.max(comp$csize)])
        gn <- igraph::V(g)$name
        ed <- ed[ed$A %in% gn & ed$B %in% gn, ]
      }
      set.seed(7); lay <- igraph::layout_with_kk(g, weights = 1 / igraph::E(g)$score)
    } else lay <- cbind(cos(2 * pi * seq_along(gn) / length(gn)), sin(2 * pi * seq_along(gn) / length(gn)))
    vn <- data.frame(Gen = gn, x = lay[, 1], y = lay[, 2])
    vn <- cbind(vn, res_df[match(vn$Gen, res_df$Gen), c("log2FC", "Resultado")])
    vn$DE <- !is.na(vn$Resultado) & vn$Resultado != "Sin cambio"
    vn$grado <- sapply(vn$Gen, function(x) sum(ed$A == x | ed$B == x))
    vn$ps <- 3 + 6 * (vn$grado - min(vn$grado)) / max(1, diff(range(vn$grado)))   # tamaño del nodo (3–9)
    es <- cbind(ed, setNames(vn[match(ed$A, vn$Gen), c("x", "y")], c("x0", "y0")),
                    setNames(vn[match(ed$B, vn$Gen), c("x", "y")], c("x1", "y1")))
    es$entre_DE <- es$A %in% vn$Gen[vn$DE] & es$B %in% vn$Gen[vn$DE]

    cat(sprintf("%d interacciones entre %d genes del panel; %d unen dos genes DE.\n",
                nrow(ed), length(gn), sum(es$entre_DE)))
    cat("Genes del panel sin interacciones (no aparecen):", paste(setdiff(rownames(counts), gn), collapse = ", "), "\n")

    lim_fc <- max(abs(vn$log2FC[vn$DE]), na.rm = TRUE)
    p_str <- ggplot() +
      geom_segment(data = es, aes(x = x0, y = y0, xend = x1, yend = y1, linewidth = score, alpha = entre_DE),
                   color = "grey30") +
      scale_alpha_manual(values = c(`TRUE` = .9, `FALSE` = .25), guide = "none") +
      scale_linewidth(range = c(.3, 2), name = "Confianza\nSTRING") +
      geom_point(data = vn, aes(x, y, fill = ifelse(DE, log2FC, NA), size = ps), shape = 21, stroke = .6) +
      scale_size_identity() +
      geom_label_repel(data = vn, aes(x, y, label = Gen, point.size = ps, fontface = ifelse(DE, "bold", "plain")),
                       size = 3.5, seed = 7, box.padding = .5, point.padding = .2, min.segment.length = 0,
                       segment.color = "grey55", segment.size = .3, label.size = 0, fill = alpha("white", .8),
                       label.padding = unit(.12, "lines"), max.overlaps = Inf) +
      scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0,
                           limits = c(-lim_fc, lim_fc), na.value = "grey88", name = "log2FC") +
      labs(title = "Red de interacciones (STRING) del panel de 37 genes",
           subtitle = "Color: genes DE en Obeso 1; aristas oscuras: unen dos genes DE",
           caption = "STRING · Homo sapiens · confianza ≥ 0,4 · tamaño del nodo: n.º de interacciones") +
      theme_void(base_size = 12) + theme(plot.title = element_text(face = "bold"), plot.caption = element_text(color = "grey40"))
    print(p_str)
    ggsave(file.path(dir_fig, "Fig_STRING_red.png"), p_str, width = 8, height = 7, dpi = 300, bg = "white")
  }
}


# ---- 4. FUNCIONES DE ENRIQUECIMIENTO------------------------------------------------ ---
# Estilo común para las figuras de enriquecimiento (g:Profiler y Enrichr)
col_fuente <- c(`GO:BP` = "#E67E22", KEGG = "#B7950B", Reactome = "#16A085", WikiPathways = "#8E44AD",
                DisGeNET = "#C0392B", `GWAS Catalog` = "#2E86C1")
fuente_corta <- function(x) {
  out <- x
  out[grepl("^GO", x)] <- "GO:BP";             out[grepl("^KEGG", x)] <- "KEGG"
  out[grepl("^REAC|^Reactome", x)] <- "Reactome"; out[grepl("^WP$|^WikiPathway", x)] <- "WikiPathways"
  out[grepl("^DisGeNET", x)] <- "DisGeNET";    out[grepl("^GWAS", x)] <- "GWAS Catalog"
  out
}
limpiar_termino <- function(x) {
  x <- sub(" WP[0-9]+$", "", x); x <- sub(" R-HSA-[0-9]+$", "", x); x <- sub(" \\(GO:[0-9]+\\)$", "", x)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}
plot_enr <- function(d, titulo, subtitulo = NULL, n = 12) {
  # d: columnas Termino, Fuente, padj, Genes (n.º de genes de la consulta en el término)
  d <- head(d[order(d$padj), ], n)
  d$Termino <- limpiar_termino(d$Termino)
  dup <- duplicated(d$Termino) | duplicated(d$Termino, fromLast = TRUE)
  d$Termino[dup] <- paste0(d$Termino[dup], " (", d$Fuente[dup], ")")
  d$Termino <- sapply(d$Termino, function(s) paste(strwrap(s, 42), collapse = "\n"))
  d$Termino <- factor(d$Termino, levels = rev(d$Termino))
  ggplot(d, aes(-log10(padj), Termino)) +
    geom_vline(xintercept = -log10(padj_cut), linetype = 2, color = "grey55") +
    geom_segment(aes(x = 0, xend = -log10(padj), yend = Termino), color = "grey85") +
    geom_point(aes(size = Genes, color = Fuente)) +
    scale_color_manual(values = col_fuente, drop = TRUE) +
    guides(color = guide_legend(order = 1, override.aes = list(size = 4)), size = guide_legend(order = 2)) +
    scale_size(range = c(2.5, 7), breaks = function(l) unique(round(seq(l[1], l[2], length.out = 4)))) +
    scale_x_continuous(expand = expansion(mult = c(0, .06)), limits = c(0, NA)) +
    labs(title = titulo, subtitle = subtitulo, x = expression(-log[10]~p~ajustado~(FDR)), y = NULL,
         size = "Genes DE", color = NULL) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
          plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
}


# ---- 5. G:PROFILER ---------------------------------------------------
if (isTRUE(params$run_enrichment)) {
  if (!requireNamespace("gprofiler2", quietly = TRUE)) stop("Instala gprofiler2")
  universo <- rownames(counts)
  gp <- function(bg) tryCatch(
    gprofiler2::gost(sig$Gen, organism = "hsapiens", sources = c("GO:BP", "KEGG", "REAC", "WP"),
                     correction_method = "fdr", user_threshold = padj_cut,
                     custom_bg = bg, domain_scope = if (is.null(bg)) "annotated" else "custom")$result,
    error = function(e) { cat("g:Profiler no disponible:", conditionMessage(e), "\n"); NULL })
  enr_gen <- gp(NULL); enr_pan <- gp(universo)
  n_terms <- function(e) if (is.null(e)) "sin respuesta (¿conexión?)" else nrow(e)
  cat("Términos significativos · fondo genoma:", n_terms(enr_gen),
      "· fondo panel de 37 genes:", n_terms(enr_pan), "\n")
  if (!is.null(enr_gen)) {
    e <- enr_gen[, c("source", "term_id", "term_name", "p_value", "intersection_size", "term_size")]
    write.csv(e, file.path(dir_tab, "08_enriquecimiento_fondo_genoma.csv"), row.names = FALSE)
    d_gp <- data.frame(Termino = e$term_name, Fuente = fuente_corta(e$source), padj = e$p_value, Genes = e$intersection_size)
    p_enr <- plot_enr(d_gp, "g:Profiler · vías y procesos", "Fondo: genoma completo")
    print(p_enr)
    ggsave(file.path(dir_fig, "Fig_Enriquecimiento.png"), p_enr, width = 7.5, height = 6, dpi = 300)
  }
}


# ---- 6. ENRICHR -----------------------------------------------------------
if (isTRUE(params$run_enrichr)) {
  if (!requireNamespace("enrichR", quietly = TRUE)) try(install.packages("enrichR"))
  dbs_all <- NULL
  if (requireNamespace("enrichR", quietly = TRUE)) {
    library(enrichR)
    setEnrichrSite("Enrichr")
    dbs_all <- tryCatch(listEnrichrDbs()$libraryName, error = function(e) NULL)
  }
  if (is.null(dbs_all)) {
    cat("enrichR no instalado o Enrichr sin conexión. Se omite este bloque.\n")
  } else {
    ultima <- function(patron) { x <- grep(patron, dbs_all, value = TRUE); if (length(x)) tail(sort(x), 1) else NULL }
    dbs <- unlist(c(ultima("^GO_Biological_Process_20"), ultima("^KEGG_20[0-9]+_Human$"), ultima("^Reactome_(Pathways_)?20"),
                    ultima("^WikiPathways?_20[0-9]+_Human$"), ultima("^DisGeNET"), ultima("^GWAS_Catalog")))
    cat("Bibliotecas usadas:", paste(dbs, collapse = ", "), "\n")

    a_tabla <- function(lst, fondo) do.call(rbind, lapply(names(lst), function(db) {
      d <- lst[[db]]; if (is.null(d) || !nrow(d)) return(NULL)
      data.frame(Fondo = fondo, Biblioteca = db, Termino = d$Term, Solapamiento = d$Overlap,
                 p = d$P.value, padj = d$Adjusted.P.value, Genes = d$Genes)
    }))
    enr <- a_tabla(enrichr(sig$Gen, dbs), "Biblioteca completa")
    enr_bg <- tryCatch(a_tabla(enrichr(sig$Gen, dbs, background = rownames(counts)), "Panel de 37 genes"),
                       error = function(e) { cat("Fondo personalizado no disponible:", conditionMessage(e), "\n"); NULL })
    enr_all <- rbind(enr, enr_bg)
    write.csv(enr_all, file.path(dir_tab, "09_enrichr.csv"), row.names = FALSE)

    resumen_enr <- aggregate(padj ~ Fondo + Biblioteca, enr_all, function(x) sum(x < padj_cut))
    names(resumen_enr)[3] <- "Terminos_padj<0.05"
    print(print(resumen_enr, row.names = FALSE))

    d_er <- data.frame(Termino = enr$Termino, Fuente = fuente_corta(enr$Biblioteca), padj = enr$padj,
                       Genes = as.numeric(sub("/.*", "", enr$Solapamiento)))
    p_enrichr <- plot_enr(d_er, "Enrichr · fenotipos y vías", "Fondo: biblioteca completa")
    print(p_enrichr)
    ggsave(file.path(dir_fig, "Fig_Enrichr.png"), p_enrichr, width = 7.5, height = 6, dpi = 300)
  }
}


# ---- 7. FIGURA COMBINADA -----------------------------------------
if (isTRUE(params$run_enrichment) && isTRUE(params$run_enrichr)) {
  if (exists("d_gp") && exists("d_er") && requireNamespace("gridExtra", quietly = TRUE)) {
    pA <- plot_enr(d_gp, "A · Vías y procesos (g:Profiler)", "Fondo: genoma completo", n = 10)
    pB <- plot_enr(subset(d_er, Fuente %in% c("DisGeNET", "GWAS Catalog")),
                   "B · Fenotipos y enfermedades (Enrichr)", "Fondo: biblioteca completa", n = 10)
    p_comb <- gridExtra::arrangeGrob(pA, pB, ncol = 2)
    grid::grid.newpage(); grid::grid.draw(p_comb)
    ggsave(file.path(dir_fig, "Fig_Enriquecimiento_combinado.png"), p_comb, width = 14, height = 6.5, dpi = 300)
  } else cat("Falta algún resultado (g:Profiler o Enrichr) o el paquete gridExtra: no se genera la figura combinada.\n")
}


# ---- 8. POR DIRECCIÓN DEL CAMBIO -----------------------------------------
listas <- list(`Más expresado en Obeso 1`   = sig$Gen[sig$Resultado == "Sube en Obeso1"],
               `Más expresado en Normopeso` = sig$Gen[sig$Resultado == "Baja en Obeso1"])
listas <- listas[lengths(listas) > 0]
for (l in names(listas)) cat(l, ":", paste(listas[[l]], collapse = ", "), "\n")

genes_txt <- function(x) gsub("[,;] *", ", ", x)

# g:Profiler: una consulta por lista
dir_gp <- NULL
if (isTRUE(params$run_enrichment) && requireNamespace("gprofiler2", quietly = TRUE)) {
  r <- tryCatch(gprofiler2::gost(listas, organism = "hsapiens", sources = c("GO:BP", "KEGG", "REAC", "WP"),
                                 correction_method = "fdr", user_threshold = padj_cut,
                                 multi_query = FALSE, evcodes = TRUE)$result,
                error = function(e) { cat("g:Profiler no disponible:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r) && nrow(r))
    dir_gp <- data.frame(Lista = r$query, Termino = r$term_name, Fuente = fuente_corta(r$source),
                         padj = r$p_value, Genes = r$intersection_size, Genes_lista = genes_txt(r$intersection))
}

# Enrichr: una consulta por lista (mismas bibliotecas que antes)
dir_er <- NULL
if (isTRUE(params$run_enrichr) && exists("dbs") && exists("a_tabla")) {
  dir_er <- do.call(rbind, lapply(names(listas), function(l) {
    x <- tryCatch(a_tabla(enrichr(listas[[l]], dbs), "Biblioteca completa"), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    x <- x[x$padj < padj_cut, ]
    if (!nrow(x)) return(NULL)
    data.frame(Lista = l, Termino = x$Termino, Fuente = fuente_corta(x$Biblioteca), padj = x$padj,
               Genes = as.numeric(sub("/.*", "", x$Solapamiento)), Genes_lista = genes_txt(x$Genes))
  }))
}

resumen_dir <- rbind(
  if (!is.null(dir_gp)) data.frame(Herramienta = "g:Profiler", as.data.frame(table(Lista = dir_gp$Lista))),
  if (!is.null(dir_er)) data.frame(Herramienta = "Enrichr", as.data.frame(table(Lista = dir_er$Lista))))
if (!is.null(resumen_dir)) { names(resumen_dir)[3] <- "Terminos_padj<0.05"; print(resumen_dir, row.names = FALSE) }
if (!is.null(dir_gp)) write.csv(dir_gp, file.path(dir_tab, "11_gprofiler_por_direccion.csv"), row.names = FALSE)
if (!is.null(dir_er)) write.csv(dir_er, file.path(dir_tab, "12_enrichr_por_direccion.csv"), row.names = FALSE)

# Figura: filas = términos, columnas = grupo con mayor expresión
plot_dir <- function(d, titulo, n = 8) {
  d <- d[order(d$Lista, d$padj), ]
  d <- do.call(rbind, lapply(split(d, d$Lista), head, n))
  d$Termino <- limpiar_termino(d$Termino)
  dup <- duplicated(paste(d$Lista, d$Termino)) | duplicated(paste(d$Lista, d$Termino), fromLast = TRUE)
  d$Termino[dup] <- paste0(d$Termino[dup], " (", d$Fuente[dup], ")")
  d <- d[!duplicated(paste(d$Lista, d$Termino)), ]
  d$Termino <- sapply(d$Termino, function(s) paste(strwrap(s, 45), collapse = "\n"))
  orden <- unique(d$Termino[order(match(d$Lista, names(listas)), d$padj)])
  d$Termino <- factor(d$Termino, levels = rev(orden))
  d$Lista <- factor(sub("Más expresado en ", "", d$Lista), levels = sub("Más expresado en ", "", names(listas)))
  ggplot(d, aes(Lista, Termino)) +
    geom_point(aes(size = Genes, fill = -log10(padj)), shape = 21, color = "grey25") +
    geom_text(aes(label = Genes_lista), nudge_x = .12, hjust = 0, size = 3, color = "grey30") +
    scale_fill_gradient(low = "#FAD7A0", high = "#C0392B", name = expression(-log[10]~FDR)) +
    scale_size(range = c(3, 8), name = "Genes", breaks = function(l) unique(round(seq(l[1], l[2], length.out = 4)))) +
    scale_x_discrete(expand = expansion(add = c(.4, 1.1))) +
    labs(title = titulo, subtitle = "Columna: grupo en el que están más expresados los genes", x = "Más expresado en", y = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_line(color = "grey93"),
          axis.text.x = element_text(face = "bold", size = 12))
}
if (!is.null(dir_gp)) {
  p_dir_gp <- plot_dir(dir_gp, "g:Profiler · enriquecimiento por dirección del cambio")
  print(p_dir_gp)
  ggsave(file.path(dir_fig, "Fig_Enriquecimiento_direccion_gprofiler.png"), p_dir_gp, width = 11, height = 7, dpi = 300)
}
if (!is.null(dir_er)) {
  p_dir_er <- plot_dir(dir_er, "Enrichr · enriquecimiento por dirección del cambio")
  print(p_dir_er)
  ggsave(file.path(dir_fig, "Fig_Enriquecimiento_direccion_enrichr.png"), p_dir_er, width = 11, height = 7, dpi = 300)
}
if (is.null(dir_gp) && is.null(dir_er)) cat("Sin resultados de enriquecimiento por dirección (¿sin conexión o sin términos significativos?).\n")



# ---- 9. COMPARACIÓN CON LA LISTA DE 3 GENES (M1 inicial / M4) --------------
# Mismo análisis de g:Profiler para LEPR, LEP y NTRK2, para comparar con el
# enriquecimiento documentado en metodo_1 (0 términos frente al panel).
if (isTRUE(params$run_enrichment) && requireNamespace("gprofiler2", quietly = TRUE)) {
  conjuntos <- list(`9 genes (M2)` = sig$Gen, `3 genes (M1 inicial / M4)` = c("LEPR", "LEP", "NTRK2"))
  n_sig <- function(genes, bg) {
    r <- tryCatch(gprofiler2::gost(genes, organism = "hsapiens", sources = c("GO:BP", "KEGG", "REAC", "WP"),
                                   correction_method = "fdr", user_threshold = padj_cut, custom_bg = bg,
                                   domain_scope = if (is.null(bg)) "annotated" else "custom")$result,
                  error = function(e) NA)
    if (identical(r, NA)) NA else if (is.null(r)) 0 else nrow(r)
  }
  comp <- data.frame(Conjunto = names(conjuntos),
                     N_genes = lengths(conjuntos),
                     Terminos_fondo_genoma = sapply(conjuntos, n_sig, bg = NULL),
                     Terminos_fondo_panel_37 = sapply(conjuntos, n_sig, bg = rownames(counts)))
  print(comp, row.names = FALSE)
  write.csv(comp, file.path(dir_tab, "00_resumen_enriquecimiento_por_conjunto.csv"), row.names = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
cat("\nListo. Resultados en", dir_out, "\n")
