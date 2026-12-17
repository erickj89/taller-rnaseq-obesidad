# Comparación de los cuatro métodos de RNA-seq

## Resultados de expresión diferencial

| Método | Genes significativos | Sobreexpresados | Infraexpresados |
|---|---:|---|---|
| M1 - Salmon + DESeq2 (inicial) | 3 | LEPR | LEP, NTRK2 |
| M1 - FASTQ corregidos (mean) | 1 | LEPR | Ninguno |
| M2 - BWA + DESeq2 | 9 | LEPR, SH2B1, PCSK1, POMC | MC4R, BDNF, NTRK2, LEP, CADM2 |
| M3 - Salmon + edgeR | 7 | LEPR, PCSK1 | MC4R, BDNF, NTRK2, LEP, CADM2 |
| M4 - Salmon + DESeq2 | 3 | LEPR | LEP, NTRK2 |

Las pruebas de sensibilidad del método 1 identificaron 9 y 10 genes significativos, respectivamente, utilizando estimaciones individuales de dispersión.

## Discusión e interpretación biológica

Los nueve genes diferencialmente expresados identificados mediante el método 2, coincidentes con una de las pruebas de sensibilidad del método 1, se relacionan con mecanismos de regulación del apetito y del balance energético (1,2).

La leptina (LEP) señala las reservas energéticas mediante LEPR; SH2B1 potencia esta señal (1,3). PCSK1 procesa POMC para generar α-MSH, que activa MC4R y favorece la saciedad (1). BDNF y su receptor TrkB (NTRK2) participan en circuitos neuronales relacionados con esta regulación (4); CADM2 se asocia a adhesión neuronal e IMC (5).

En Obeso 1 aumentaron LEPR, SH2B1, POMC y PCSK1, mientras disminuyeron LEP, MC4R, BDNF, NTRK2 y CADM2: un patrón compatible con desajustes de la vía leptina–melanocortina, sin demostrar compensación ni causalidad.

La relevancia de estos genes está respaldada por estudios sobre obesidad humana, especialmente MC4R, cuya deficiencia constituye la causa monogénica más frecuente (2,6). Sin embargo, las diferencias de expresión observadas no demuestran mutaciones ni alteraciones de la función proteica.

## Conclusión

Comparamos cuatro flujos de análisis de RNA-seq en cinco muestras simuladas (dos de Obeso 1 y tres de Normopeso). Vimos que la forma de preparar las lecturas, cuantificar, normalizar y estimar la dispersión cambia qué genes aparecen como diferencialmente expresados: en los resultados principales hubo desde uno hasta nueve genes significativos. Las distintas pruebas del método 1 también mostraron cuánto dependen los resultados de las decisiones técnicas y estadísticas.

LEPR fue el único gen significativo en los cuatro resultados principales. Los métodos 2 y 3 coincidieron en siete genes, y el método 4 obtuvo los mismos tres que el análisis inicial del método 1: LEPR, LEP y NTRK2. Además, los nueve genes significativos del método 2 cambiaron en la misma dirección en el método 4, aunque seis de ellos no llegaron a ser significativos. Esto indica que los patrones son consistentes, pero no equivale a una replicación biológica independiente.

El parecido entre el método 4 y el análisis inicial del método 1 puede deberse a que siguen estrategias similares, aunque esto no basta para atribuir las diferencias entre métodos a una sola causa, ni para decir que uno es mejor solo porque detecta más genes.

Los genes que se repiten están relacionados con la regulación del apetito y del balance energético, aunque las pruebas de enriquecimiento funcional documentadas no encontraron términos significativos. Los resultados tampoco se pueden generalizar fácilmente: hay pocas muestras, el panel de genes es simulado y preseleccionado, y la edad se confunde con el grupo. Se trata, entonces, de hallazgos exploratorios que no permiten hablar de causalidad.

## Referencias bibliográficas

1. van der Klaauw AA, Farooqi IS. The hunger genes: pathways to obesity. Cell. 2015;161(1):119-132. DOI: [10.1016/j.cell.2015.03.008](https://doi.org/10.1016/j.cell.2015.03.008). PMID: 25815990.

2. Loos RJF, Yeo GSH. The genetics of obesity: from discovery to biology. Nat Rev Genet. 2022;23(2):120-133. DOI: [10.1038/s41576-021-00414-z](https://doi.org/10.1038/s41576-021-00414-z). PMID: 34556834.

3. Rui L. SH2B1 regulation of energy balance, body weight, and glucose metabolism. World J Diabetes. 2014;5(4):511-526. DOI: [10.4239/wjd.v5.i4.511](https://doi.org/10.4239/wjd.v5.i4.511). PMID: 25126397.

4. Xu B, Goulding EH, Zang K, Cepoi D, Cone RD, Jones KR, et al. Brain-derived neurotrophic factor regulates energy balance downstream of melanocortin-4 receptor. Nat Neurosci. 2003;6(7):736-742. DOI: [10.1038/nn1073](https://doi.org/10.1038/nn1073). PMID: 12796784.

5. Rathjen T, Yan X, Kononenko NL, Ku MC, Song K, Ferrarese L, et al. Regulation of body weight and energy homeostasis by neuronal cell adhesion molecule 1. Nat Neurosci. 2017;20(8):1096-1103. DOI: [10.1038/nn.4590](https://doi.org/10.1038/nn.4590). PMID: 28628102.

6. Farooqi IS, Keogh JM, Yeo GS, Lank EJ, Cheetham T, O'Rahilly S. Clinical spectrum of obesity and mutations in the melanocortin 4 receptor gene. N Engl J Med. 2003;348(12):1085-1095. DOI: [10.1056/NEJMoa022050](https://doi.org/10.1056/NEJMoa022050). PMID: 12646665.
