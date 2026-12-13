> **Alcance:** interpretación y enriquecimiento del análisis inicial de 3 genes, anterior a la reconstrucción de los FASTQ. Los resultados corregidos están descritos por separado en [reanalisis_fastq_corregidos.md](reanalisis_fastq_corregidos.md).

# Interpretación biológica y enriquecimiento funcional

## 1. Interpretación de los genes significativos

Comparación: Obeso 1 frente a Normopeso.

| Gen | log2FC | padj | Función biológica |
|---|---:|---:|---|
| LEP | -1.6528 | 0.007791 | Hormona leptina: regulación del apetito y balance energético |
| LEPR | 2.4294 | 0.000931 | Receptor de leptina: señalización del estado energético |
| NTRK2 | -2.5902 | 0.001103 | Receptor de BDNF: señalización neuronal y regulación del apetito |

LEPR presenta mayor expresión en Obeso 1.
LEP y NTRK2 presentan menor expresión en Obeso 1.

Los tres genes participan en mecanismos relacionados con
la regulación del apetito y la homeostasis energética.

## 2. Enriquecimiento funcional

Herramienta: gprofiler2 (R).

- Organismo: Homo sapiens.
- Genes de entrada: LEP, LEPR y NTRK2.
- Universo de referencia: 37 genes analizados.
- Bases de datos: GO Biological Process y Reactome.
- Corrección estadística: FDR.
- Umbral de significación: p ajustado < 0.05.

Código reproducible: metodo_1/scripts/enriquecimiento.R

## 3. Resultados

No se identificaron procesos biológicos ni rutas
metabólicas significativamente enriquecidos.

Términos identificados sin significación estadística:
- Cell activation: FDR = 0.095645.
- Response to peptide: FDR = 0.095645.

Total de términos significativos: 0.

## 4. Interpretación y limitaciones

Aunque los tres genes significativos tienen funciones
relacionadas con la regulación energética y el apetito,
no se demostró enriquecimiento funcional significativo.

El reducido número de genes significativos limita
la capacidad estadística del análisis de enriquecimiento.

Además, los datos son simulados y se analizaron
solamente cinco muestras (2 obesas y 3 normopeso).

Estos resultados describen asociaciones de expresión,
pero no permiten establecer relaciones causales.

## 5. Archivos locales

- resultados/enriquecimiento/enriquecimiento.rds
- resultados/enriquecimiento/tabla_enriquecimiento.csv

## 6. Referencias

- NCBI Gene: LEP, LEPR y NTRK2.
- The genetics of obesity: from discovery to biology.
- gprofiler2: documentación oficial de CRAN.
