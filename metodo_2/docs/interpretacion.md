# Interpretación biológica

[← Volver al README](../README.md)

## Contexto

Casi todos los genes diferencialmente expresados forman parte del **circuito hipotalámico que regula el apetito y el balance energético**:

* La **leptina (LEP)**, producida por el tejido adiposo, informa al cerebro de las reservas de grasa.
* Actúa sobre su **receptor (LEPR)** en las neuronas POMC del núcleo arcuato; **SH2B1** potencia la señal del receptor.
* Estas neuronas producen **POMC**, que la enzima **PCSK1** procesa para generar α-MSH.
* La α-MSH activa el receptor **MC4R** en el núcleo paraventricular, que inhibe el apetito.
* La vía **BDNF/TrkB (NTRK2)** actúa por debajo de MC4R reforzando la saciedad.

## Genes diferencialmente expresados

| Gen | Función resumida | En Obeso 1 |
|---|---|---|
| LEP | Leptina: hormona del tejido adiposo que señala saciedad | Baja |
| LEPR | Receptor de la leptina en el hipotálamo | Sube |
| SH2B1 | Adaptador que potencia la señal del receptor de leptina (vía JAK2) | Sube |
| POMC | Precursor de las melanocortinas (α-MSH) | Sube |
| PCSK1 | Enzima que procesa POMC para producir α-MSH | Sube |
| MC4R | Receptor de α-MSH; su activación inhibe el apetito | Baja |
| BDNF | Factor neurotrófico que actúa por debajo de MC4R para promover la saciedad | Baja |
| NTRK2 | TrkB: receptor de BDNF | Baja |
| CADM2 | Molécula de adhesión neuronal; locus asociado al IMC en estudios GWAS | Baja |

## Patrón observado

En Obeso 1 están **aumentados** los componentes que generan y transmiten la señal de saciedad (LEPR, SH2B1, POMC y PCSK1), pero está **reducido el receptor final (MC4R)** y la vía efectora (BDNF/NTRK2). El patrón sugiere una señal de saciedad que se emite pero no llega a ejecutarse. El aumento de la parte superior de la vía podría interpretarse como un intento compensatorio.

## Relevancia

* La pérdida de función de **MC4R** es la causa monogénica más frecuente de obesidad en humanos.
* Las alteraciones en **BDNF** y **NTRK2** se asocian a hiperfagia y obesidad.
* Las mutaciones en **LEP, LEPR, POMC, PCSK1 y SH2B1** causan formas monogénicas de obesidad.

Los resultados son coherentes con la hipótesis de que la alteración de esta vía se relaciona con el fenotipo.

## Punto a discutir

**LEP aparece reducida en Obeso 1**, mientras que en la obesidad común la leptina suele estar *elevada* (resistencia a la leptina). El patrón se asemeja más a una deficiencia de la vía que a una resistencia. Además, la leptina se expresa sobre todo en el tejido adiposo y el resto de genes en el hipotálamo, por lo que este resultado debe interpretarse con cautela en un modelo simulado.

> Las afirmaciones sobre la función de cada gen deben contrastarse con fuentes como GeneCards, OMIM o PubMed antes de incluirlas en el póster.

## Limitaciones

* **Confusión entre grupo y edad:** Obeso 1 son adultos (40 y 80 años) y Normopeso son niños (1-10 años). El sexo tampoco está equilibrado.
* **Tamaño muestral reducido** (2 frente a 3) y **datos simulados**, con una variabilidad intragrupo casi nula; con datos reales los p-valores serían menos extremos.
* **Profundidad de secuenciación muy baja** (≈ 1.250 fragmentos por muestra).
* **Incidencia en los FASTQ pareados**, que obligó a alinear como single-end.
* **Análisis válido solo a nivel de gen:** la ambigüedad entre isoformas (MAPQ ≈ 0,6) impide estudiar transcritos concretos.
* **Panel de 37 genes preseleccionados**, que sesgaría cualquier análisis de enriquecimiento hacia procesos relacionados con la obesidad.
