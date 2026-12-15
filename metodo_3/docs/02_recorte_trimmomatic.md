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
