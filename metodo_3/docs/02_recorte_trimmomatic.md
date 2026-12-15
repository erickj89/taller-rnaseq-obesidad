# 02. Recorte de lecturas con Trimmomatic

## Objetivo
Eliminar adaptadores de secuenciación (`TruSeq3-PE`) y recortar bases de baja calidad en las 5 muestras pareadas (`AbrahamSimpson`, `BartSimpson`, `HomerSimpson`, `LisaSimpson`, `MaggieSimpson`) partiendo de `00_inputs/Fastqs/`. Las lecturas pareadas válidas se guardan en `02_trimmomatic/` y las lecturas huérfanas (`unpaired`) en `02_trimmomatic/unpaired/`.

## Preparación y ruta de adaptadores
Cada miembro del equipo localiza la ruta exacta de `TruSeq3-PE.fa` dentro de su entorno Conda activo en WSL:

```bash
find "\$CONDA_PREFIX" -name "TruSeq3-PE.fa"
```
## Ejecución del recorte
Se aplica trimmomatic PE (-threads 4 -phred33) con comandos explícitos por muestra, sustituyendo RUTA_TRUSEQ3_PE_FA por la ruta obtenida en cada máquina:

```bash
for sample in AbrahamSimpson BartSimpson HomerSimpson LisaSimpson MaggieSimpson; do
    trimmomatic PE -threads 4 -phred33 \
        "00_inputs/Fastqs/\${sample}_R1.fastq.gz" \
        "00_inputs/Fastqs/\${sample}_R2.fastq.gz" \
        "02_trimmomatic/\${sample}_R1_paired.fastq.gz" \
        "02_trimmomatic/unpaired/\${sample}_R1_unpaired.fastq.gz" \
        "02_trimmomatic/\${sample}_R2_paired.fastq.gz" \
        "02_trimmomatic/unpaired/\${sample}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:RUTA_TRUSEQ3_PE_FA:2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50
done
```

## Prámetros configurados
- **ILLUMINACLIP**: Recorta adaptadores TruSeq3-PE permitiendo hasta 2 desajustes en la semilla, con umbrales de corte de 30 (emparejamiento de adaptador) y 10 (recorte).

- **LEADING:3** y **TRAILING:3**: Elimina bases iniciales y finales con calidad inferior a Q3.

- **SLIDINGWINDOW:4:20**: Recorta la lectura cuando el promedio de calidad en una ventana deslizante de 4 bases baja de Q20.

- **MINLEN:50**: Descarta lecturas finales cuya longitud queda por debajo de 50 pb

## Métricas de retención

| Muestra | Input Read Pairs | Both Surviving | Forward Only Surviving | Reverse Only Surviving | Dropped |
|---|---|---|---|---|---|
| AbrahamSimpson | 1.320 | 1.301 (98,56 %) | 19 (1,44 %) | 0 (0,00 %) | 0 (0,00 %) |
| BartSimpson | 1.328 | 1.315 (99,02 %) | 13 (0,98 %) | 0 (0,00 %) | 0 (0,00 %) |
| HomerSimpson | 1.320 | 1.299 (98,41 %) | 21 (1,59 %) | 0 (0,00 %) | 0 (0,00 %) |
| LisaSimpson | 1.320 | 1.306 (98,94 %) | 14 (1,06 %) | 0 (0,00 %) | 0 (0,00 %) |
| MaggieSimpson | 1.328 | 1.303 (98,12 %) | 21 (1,58 %) | 4 (0,30 %) | 0 (0,00 %) |

## Interpretación
* **Retención pareada elevada:** Todas las muestras conservan entre el **98,12 %** (`MaggieSimpson`) y el **99,02 %** (`BartSimpson`) de los pares en ambos extremos (`Both Surviving`), sumando **6.524 de 6.616 pares (98,61 %)**.
* **Lecturas huérfanas (`unpaired`):** Se registran entre 13 y 21 lecturas `Forward Only` por muestra (0,98 %–1,59 %) y únicamente 4 lecturas `Reverse Only` en `MaggieSimpson` (0,30 %), almacenadas en `02_trimmomatic/unpaired/`.
* **Sin pérdidas totales:** El porcentaje de `Dropped` es del **0,00 %** en las 5 muestras bajo los criterios `ILLUMINACLIP:...:2:30:10`, `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:20` y `MINLEN:50`.
