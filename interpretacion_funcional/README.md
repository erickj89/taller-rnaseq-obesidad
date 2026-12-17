# Interpretación funcional: enriquecimiento, red STRING y vía leptina-melanocortina

Análisis común a las metodologías: interpreta la función biológica de los genes diferencialmente expresados entre **Obeso 1** y **Normopeso**.

## Objetivo

Comprobar si los genes diferencialmente expresados comparten funciones o vías biológicas, si forman una red de interacciones y en qué punto del circuito hipotalámico del apetito actúan, distinguiendo los genes con mayor expresión en cada grupo.

## Datos de entrada

El análisis parte de archivos que ya están en el repositorio:

* `metodo_2/resultados/tablas/genes_diferenciales.csv`: los **9 genes** diferencialmente expresados del método 2 (padj < 0,05 y |log2FC| > 0,58), con su log2FC.
  * Más expresados en Obeso 1: LEPR, SH2B1, PCSK1 y POMC.
  * Más expresados en Normopeso: MC4R, LEP, BDNF, NTRK2 y CADM2.
* `metodo_2/datos/matriz_conteos.tsv`: solo se usa para obtener el universo del panel (37 genes).

Se eligió esta lista porque es el conjunto más amplio documentado y coincide con las pruebas de sensibilidad del método 1 (F: 9 genes) y, salvo POMC y SH2B1, con el método 3. Como comparación, el apartado 9 del script repite g:Profiler con los 3 genes del método 1 inicial y del método 4 (LEPR, LEP y NTRK2).

## Desarrollo del análisis

1. **Esquema de la vía leptina-melanocortina.** Sitúa los genes del panel en el circuito tejido adiposo → núcleo arcuato → núcleo paraventricular → señal efectora y colorea cada uno con su log2FC. Las conexiones proceden de la literatura, no se infieren de los datos.
2. **Red de interacciones (STRING).** Interacciones proteína-proteína entre los 37 genes del panel (*Homo sapiens*, confianza combinada ≥ 0,4), mediante la API de STRING.
3. **Enriquecimiento con g:Profiler.** Bases de datos GO:BP, KEGG, Reactome y WikiPathways; corrección FDR.
4. **Enriquecimiento con Enrichr** (paquete `enrichR`). Versiones más recientes de GO:BP, KEGG, Reactome, WikiPathways, DisGeNET y GWAS Catalog. DisGeNET y GWAS Catalog añaden enfermedades y rasgos.
5. **Enriquecimiento por dirección del cambio.** Se repiten g:Profiler y Enrichr por separado con los genes más expresados en Obeso 1 y con los más expresados en Normopeso.

### Dos fondos de comparación

El enriquecimiento se calcula frente a dos universos, porque responden a preguntas distintas:

| Fondo | Pregunta | Resultado esperado |
|---|---|---|
| Genoma completo / biblioteca completa | ¿Qué funciones comparten estos genes? | Términos de apetito, saciedad y obesidad |
| Panel de 37 genes | ¿Están estos genes sobrerrepresentados *dentro* del panel? | Pocos o ningún término, porque todo el panel ya está centrado en obesidad |

El enriquecimiento documentado en el método 1 (0 términos) usa el fondo del panel, así que es compatible con estos resultados. Frente al genoma, el enriquecimiento confirma la coherencia biológica de la lista, pero no es un descubrimiento independiente: el panel se diseñó con genes de obesidad.

## Resultados

La interpretación detallada está en [docs/interpretacion_funcional.md](docs/interpretacion_funcional.md).

* **Vía:** en Obeso 1 aumenta la señal de leptina y la producción de α-MSH (LEPR, SH2B1, POMC, PCSK1) y disminuye el eje efector MC4R → BDNF → TrkB (NTRK2).
* **STRING:** los 9 genes forman un módulo muy conectado; CADM2 queda en la periferia.
* **Enriquecimiento frente al genoma:** hiperfagia, aumento del apetito, obesidad (mórbida, monogénica, pediátrica), *hunger and satiety*, *feeding behavior* y señalización BDNF → NTRK2.
* **Por dirección:** los genes de Obeso 1 explican los términos de señalización de leptina y de procesamiento de POMC; los de Normopeso, los de BDNF/TrkB.

## Reproducibilidad

Desde la **carpeta raíz del repositorio** (requiere conexión a internet):

```r
source("interpretacion_funcional/scripts/enriquecimiento_string.R")
```

Paquetes: `ggplot2`, `ggrepel`, `gprofiler2`, `enrichR`, `igraph` y `gridExtra`. Si un servicio web no responde, el script omite ese bloque y continúa. Para STRING sin conexión se puede descargar la red desde string-db.org e indicarla en `params$string_tsv`.

```
interpretacion_funcional/
├── README.md
├── docs/
│   └── interpretacion_funcional.md
├── scripts/
│   └── enriquecimiento_string.R
└── resultados/
    ├── figuras/   <- vía, STRING, enriquecimiento (global, combinado y por dirección)
    └── tablas/    <- términos significativos, interacciones STRING y resumen por conjunto
```

## Herramientas

| Etapa | Herramientas |
|---|---|
| Enriquecimiento | gprofiler2 (g:Profiler), enrichR (Enrichr) |
| Interacciones | API de STRING, igraph |
| Visualización | ggplot2, ggrepel, gridExtra |

## Alcance

Los resultados dependen de la lista de genes de entrada, que cambia entre metodologías (de 1 a 9 genes). Se trata de un panel simulado y preseleccionado de 37 genes con 2 frente a 3 muestras, y el grupo está confundido con la edad. El enriquecimiento y la red describen asociaciones conocidas en bases de datos; no demuestran un mecanismo causal ni resistencia a la leptina.
