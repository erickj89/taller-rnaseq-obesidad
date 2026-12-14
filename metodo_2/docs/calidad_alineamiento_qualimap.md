# Calidad del alineamiento con Qualimap

[← Volver al README](../README.md)

## Objetivo

Evaluar la calidad del alineamiento y comparar las cinco muestras entre sí.

## Procedimiento

Se crea un fichero de configuración con el nombre de cada muestra y la ruta a su BAM, y se ejecuta Qualimap en modo multi-muestra. La opción `-r` analiza primero cada BAM por separado.

```bash
for i in $(cat muestras.txt); do echo -e "$i\tMapped/Filtered/${i}_sorted.bam"; done > multi_config.txt
qualimap multi-bamqc -d multi_config.txt -r -outdir Resultados_qualimap
```

## Resultados

### Resumen global

| Métrica | Valor |
|---|---|
| Número de muestras | 5 |
| Lecturas alineadas (total) | 13.231 |
| Cobertura media | 0,08 X |
| Contenido GC medio | 46,18 % |
| Calidad de mapeo media (MAPQ) | 0,6 |

### Estadísticas por muestra

| Muestra | Cobertura media | Desv. típica | % GC | MAPQ medio | Inserto mediano |
|---|---|---|---|---|---|
| Abraham | 0,0757 | 0,41 | 46,26 | 0,61 | 0 |
| Bart | 0,0763 | 0,41 | 46,30 | 0,61 | 0 |
| Homer | 0,0758 | 0,41 | 46,07 | 0,55 | 0 |
| Lisa | 0,0755 | 0,41 | 46,30 | 0,53 | 0 |
| Maggie | 0,0762 | 0,42 | 45,98 | 0,69 | 0 |

Las cinco muestras son técnicamente equivalentes. Tres valores parecen bajos, pero son esperables al alinear RNA-seq frente a un transcriptoma.

### 1. Calidad de mapeo baja (MAPQ ≈ 0,6)

![Histograma de calidad de mapeo](../resultados/figuras/qualimap_mapping_quality_histogram.png)

* La MAPQ va de 0 a 60 en BWA: 60 indica que la lectura encaja en un único sitio y 0 que encaja igual de bien en varios.
* Casi todas las posiciones tienen **MAPQ 0** y solo una pequeña fracción alcanza MAPQ 60.
* La referencia contiene 706 transcritos de solo 37 genes (ADCY3 tiene 55, KIAA1109 86, NTRK2 49...). Los transcritos de un mismo gen **comparten la mayoría de sus exones**, de modo que la lectura encaja igual de bien en varias isoformas.

![Esquema de la MAPQ con isoformas](../resultados/figuras/esquema_mapq_isoformas.png)

**No es un error de alineamiento:** la lectura se asigna correctamente a su **gen**, pero no a un **transcrito** concreto. Es la justificación técnica de agregar los recuentos a nivel de gen.

### 2. Cobertura media baja (0,08 X)

Cobertura = bases leídas / tamaño de la referencia ≈ (2.640 lecturas × 148 pb) / 5.136.340 pb ≈ 0,076 X.

Se debe al escaso número de lecturas frente al tamaño del transcriptoma, y no se puede modificar repitiendo el análisis. En RNA-seq la cobertura depende de la expresión de cada gen y no se usa como criterio de calidad; la desviación típica (0,41, más de cinco veces la media) refleja esa cobertura desigual.

### 3. Tamaño de inserto 0

Es consecuencia del alineamiento single-end, que no permite medir el fragmento completo.

## Conclusión

El alineamiento es correcto y homogéneo entre muestras. La ambigüedad entre isoformas obliga a realizar el análisis a nivel de gen, no de transcrito.
