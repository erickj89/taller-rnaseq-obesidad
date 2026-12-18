# Interpretación funcional de los genes diferencialmente expresados

> **Alcance:** lista de 9 genes del método 2 (DESeq2, dispersión gen a gen). Código: [`scripts/enriquecimiento_string.R`](../scripts/enriquecimiento_string.R).

## 1. Genes analizados

| Gen | Sentido en Obeso 1 | Cambio | Función |
|---|---|---:|---|
| LEPR | ↑ | ×2,97 | Receptor de leptina en neuronas del núcleo arcuato |
| SH2B1 | ↑ | ×1,77 | Adaptador que potencia la señal LEPR–JAK2 |
| PCSK1 | ↑ | ×1,75 | Prohormona convertasa 1/3: procesa POMC hacia α-MSH |
| POMC | ↑ | ×1,72 | Precursor de α-MSH, agonista de MC4R (saciedad) |
| MC4R | ↓ | ×0,30 | Receptor de melanocortina 4; su pérdida de función es la causa monogénica más frecuente de obesidad |
| LEP | ↓ | ×0,57 | Leptina, producida por el tejido adiposo |
| BDNF | ↓ | ×0,57 | Neurotrofina que actúa por debajo de MC4R |
| NTRK2 | ↓ | ×0,57 | Receptor TrkB de BDNF |
| CADM2 | ↓ | ×0,57 | Molécula de adhesión neuronal; locus GWAS de IMC |

## 2. Esquema de la vía

![Vía leptina-melanocortina](../resultados/figuras/Fig_Via_leptina_melanocortina.png)

En Obeso 1 aumenta la parte que recibe la señal de leptina y produce α-MSH (LEPR, SH2B1, POMC, PCSK1) y disminuye la parte efectora (MC4R y, por debajo, BDNF/TrkB). El patrón es compatible con una señal de saciedad que se genera pero no se transmite. Las conexiones del esquema proceden de la literatura; solo el color sale de los datos.

## 3. Red de interacciones (STRING)

![Red STRING](../resultados/figuras/Fig_STRING_red.png)

Los 9 genes forman un núcleo muy conectado con aristas de alta confianza (LEPR–LEP–POMC–PCSK1–MC4R–SH2B1 y BDNF–NTRK2). CADM2 queda en la periferia, unido solo por conexiones débiles. Otros genes bien conectados del panel (AGRP, MRAP2, SIM1, FTO, TMEM18) no cambian de expresión.

## 4. Enriquecimiento funcional

![Enriquecimiento combinado](../resultados/figuras/Fig_Enriquecimiento_combinado.png)

**Frente al genoma.** g:Profiler destaca *6q16 copy number variation* (región cuyas deleciones causan obesidad hiperfágica tipo Prader-Willi), *hunger and satiety*, *feeding behavior* y la señalización BDNF → NTRK2 (Reactome). Enrichr destaca hiperfagia y aumento del apetito, seguidos de peso corporal, sobrepeso y obesidad (mórbida, monogénica, pediátrica). Anorexia y bulimia aparecen porque BDNF, NTRK2 y la vía de la melanocortina también se han estudiado en trastornos de la conducta alimentaria.

**Frente al panel de 37 genes.** [Completar con `resultados/tablas/00_resumen_enriquecimiento_por_conjunto.csv` tras ejecutar el script.] Este fondo es el mismo que usó el método 1, que no encontró términos significativos con 3 genes.

## 5. Enriquecimiento por dirección del cambio

![g:Profiler por dirección](../resultados/figuras/Fig_Enriquecimiento_direccion_gprofiler.png)
![Enrichr por dirección](../resultados/figuras/Fig_Enriquecimiento_direccion_enrichr.png)

| Más expresados en | Genes | Términos característicos |
|---|---|---|
| Obeso 1 | LEPR, SH2B1, PCSK1, POMC | Señalización de leptina, adipocitocinas, biosíntesis y metabolismo de hormonas peptídicas, déficit de ACTH/POMC |
| Normopeso | MC4R, LEP, BDNF, NTRK2, CADM2 | Señalización BDNF → TrkB (PLCG1, PI3K, RAS, FYN, CDK5, RAC1), región 6q16, trastornos de la conducta alimentaria |

Hiperfagia y aumento del apetito aparecen en las dos listas porque ambas forman parte de la misma red reguladora.

## 6. Limitaciones

* Los términos dependen de la lista de entrada: con 3 genes (métodos 1 inicial y 4) o 1 gen (método 1 corregido) la potencia es mucho menor.
* Frente al genoma, el enriquecimiento refleja en parte la selección del panel; no es una validación independiente.
* Panel simulado de 37 genes, 2 frente a 3 muestras y grupo confundido con la edad.
* Las bases de datos describen asociaciones conocidas; no demuestran un mecanismo causal.
* Aunque los términos estén ordenados y corregidos por significación (FDR), algunos dependen de uno o dos genes de la lista. Además, muchos términos se solapan y no son hallazgos independientes (se pued rvisar cada termino con intersection en g:Profiler, Genes en Enrichr).
