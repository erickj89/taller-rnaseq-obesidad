# Cuantificación por gen

[← Volver al README](../README.md)

## Objetivo

Obtener el número de fragmentos de cada gen en cada muestra, sumando todos sus transcritos mediante `Transcrito_a_Gen.tsv`, y construir la matriz de conteos para DESeq2.

## Estrategia

* Se cuentan **fragmentos**, no lecturas: si un fragmento tiene sus dos lecturas (R1 y R2), cuenta una sola vez.
* Los recuentos se agregan **por gen**, porque las lecturas no pueden asignarse con seguridad a un transcrito concreto (ver [Calidad del alineamiento](calidad_alineamiento_qualimap.md)).

## 1. Conteo inicial

```bash
mkdir -p Counts
for i in $(cat muestras.txt); do samtools view -F 2308 Mapped/Filtered/${i}_sorted.bam | awk -F'\t' -v OFS='\t' 'NR==FNR{g[$1]=$2; next} {n=$1; sub(/\/[12]$/,"",n); print n, g[$3]}' Transcrito_a_Gen.tsv - | sort -u | cut -f2 | sort | uniq -c | awk -v OFS='\t' '{print $2,$1}' > Counts/${i}_genes.txt; done
```

| Paso | Función |
|---|---|
| `samtools view -F 2308` | Solo alineamientos primarios (excluye lecturas no alineadas, secundarias y suplementarias: 4 + 256 + 2048) |
| Primer `awk` | Traduce el transcrito de cada lectura a su gen y elimina el sufijo `/1` o `/2` del nombre |
| `sort -u` | Cada fragmento cuenta una vez por gen aunque tenga sus dos lecturas |
| `sort \| uniq -c` | Número de fragmentos por gen |

**Resultado:** los 37 genes tienen lecturas en las cinco muestras, con una suma de **1.263 fragmentos** en Abraham.

## 2. Comprobación: fragmentos distintos en Abraham

```bash
zcat Trimmed/AbrahamSimpson_R1_filtered.fastq.gz Trimmed/AbrahamSimpson_R2_filtered.fastq.gz | awk 'NR%4==1' | sed -E 's#/[12]$##' | sort -u | wc -l
```

**Resultado:** 1.256 fragmentos distintos. La suma de conteos (1.263) era 7 fragmentos superior, de modo que algunos fragmentos se estaban contando dos veces.

## 3. Comprobación: fragmentos asignados a más de un gen

```bash
samtools view -F 2308 Mapped/Filtered/AbrahamSimpson_sorted.bam | awk -F'\t' -v OFS='\t' 'NR==FNR{g[$1]=$2; next} {n=$1; sub(/\/[12]$/,"",n); print n, g[$3]}' Transcrito_a_Gen.tsv - | sort -u | awk -F'\t' '{c[$1]++; genes[$1]=genes[$1]" "$2} END{for(n in c) if(c[n]>1) print n, genes[n]}'
```

| Fragmento | Genes asignados |
|---|---|
| NM_194251.3_… (×3) | FTO + GPR151 |
| NM_000939.4_… (×2) | FTO + POMC |
| NM_001003679.3_2_0 | FTO + LEPR |
| NM_138712.5_1_1 | FTO + PPARG |

**Resultado:** 7 fragmentos (0,6 %) con una lectura alineada en su gen y la otra en un transcrito de FTO. Al no poder asignarse a un único gen, se descartan del conteo final, siguiendo el mismo criterio que herramientas como featureCounts.

## 4. Conteo final corregido

Se añade un paso (`c[n]==1`) que conserva solo los fragmentos asignados a un único gen.

```bash
for i in $(cat muestras.txt); do samtools view -F 2308 Mapped/Filtered/${i}_sorted.bam | awk -F'\t' -v OFS='\t' 'NR==FNR{g[$1]=$2; next} {n=$1; sub(/\/[12]$/,"",n); print n, g[$3]}' Transcrito_a_Gen.tsv - | sort -u | awk -F'\t' '{c[$1]++; gen[$1]=$2} END{for(n in c) if(c[n]==1) print gen[n]}' | sort | uniq -c | awk -v OFS='\t' '{print $2,$1}' > Counts/${i}_genes.txt; done
```

**Resultado:** los 37 genes mantienen lecturas en las cinco muestras y la suma de Abraham pasa a **1.249 fragmentos** (1.256 − 7).

## 5. Matriz de conteos

```bash
(echo -e "Gene\t$(paste -sd'\t' muestras.txt)"; paste $(for i in $(cat muestras.txt); do echo Counts/${i}_genes.txt; done) | cut -f1,2,4,6,8,10) > Counts/matriz_conteos.tsv
```

La matriz completa se encuentra en [`datos/matriz_conteos.tsv`](../datos/matriz_conteos.tsv). Los genes con diferencias entre grupos son:

| Gen | Abraham (O1) | Homer (O1) | Bart (N) | Lisa (N) | Maggie (N) |
|---|---|---|---|---|---|
| LEPR | 55 | 56 | 16 | 24 | 16 |
| SH2B1 | 56 | 56 | 32 | 31 | 32 |
| PCSK1 | 56 | 55 | 32 | 31 | 32 |
| POMC | 54 | 55 | 32 | 32 | 31 |
| MC4R | 8 | 8 | 32 | 16 | 32 |
| BDNF | 32 | 32 | 56 | 56 | 56 |
| CADM2 | 32 | 32 | 56 | 56 | 56 |
| LEP | 32 | 32 | 56 | 56 | 56 |
| NTRK2 | 32 | 32 | 56 | 56 | 56 |

*O1: Obeso 1; N: Normopeso.*

* 28 de los 37 genes presentan ≈ 32 fragmentos en todas las muestras (nivel basal de la simulación). Las variaciones de 1-3 fragmentos se deben a los fragmentos ambiguos descartados.
* Nueve genes muestran diferencias claras y consistentes entre grupos. Los mayores cambios corresponden a LEPR y MC4R.

La matriz y el fichero `Design.csv` se copiaron a Windows para el análisis en R (ver [Expresión diferencial con DESeq2](expresion_diferencial_deseq2.md)).
