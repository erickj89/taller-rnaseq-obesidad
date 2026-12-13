> **Resultado inicial (antes de verificar R1/R2).** El análisis corregido y las pruebas posteriores están documentados por separado en [reanalisis_fastq_corregidos.md](reanalisis_fastq_corregidos.md) y [pruebas_sensibilidad_deseq2.md](pruebas_sensibilidad_deseq2.md).

# Análisis de expresión diferencial con DESeq2

## Comparación
Obeso 1 (Abraham y Homer) vs. Normopeso (Bart, Lisa y Maggie).

## Metodología
- Herramienta: DESeq2 en R.
- Entrada: objeto txi generado por tximport.
- Diseño estadístico: ~ grupo.
- Referencia: Normopeso.
- Normalización realizada por DESeq2.
- Criterio de significación: padj < 0.05.

Código reproducible: [metodo_1/scripts/DESeq2.R](../scripts/DESeq2.R)

## Resultados
Se analizaron 37 genes y se identificaron 3 significativos.

| Gen | log2FC | padj | Interpretación |
|---|---:|---:|---|
| LEPR | 2.4294 | 0.000931 | Sobreexpresado en Obeso 1 |
| NTRK2 | -2.5902 | 0.001103 | Infraexpresado en Obeso 1 |
| LEP | -1.6528 | 0.007791 | Infraexpresado en Obeso 1 |

Los demás genes no alcanzaron significación con padj < 0.05.

## Archivos locales
- resultados/deseq2/dds.rds
- resultados/deseq2/expresion_diferencial.csv
- resultados/deseq2/recuentos_normalizados.csv

## Limitaciones
Los datos son simulados y se dispone de pocas muestras.
Los resultados deben interpretarse en este contexto.
