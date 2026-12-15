## 4. Indexación y cuantificación de transcritos con Salmon (`03_salmon_index/` y `04_salmon_quant/`)

Una vez validadas las lecturas filtradas tras Trimmomatic, se procede a la pseudoalineación y estimación de abundancias a nivel de transcrito mediante **Salmon** en modo *paired-end*.

### Metodología y ejecución

1. **Construcción del índice (`salmon index`):**
   Se genera un índice de *k-mers* con tamaño `-k 31` (valor óptimo estándar para lecturas de ~150 pb) a partir del transcriptoma de referencia (`00_inputs/Referencia.fasta`), almacenándolo en `03_salmon_index/`.

   ```bash
   salmon index \
       -t 00_inputs/Referencia.fasta \
       -i 04_salmon_index \
       -k 31
   ```
2. **Cuantificación por muestra (`salmon quant`):**
Se cuantifican las abundancias de cada muestra empleando las lecturas pareadas limpias (*_R1_paired.fastq.gz y *_R2_paired.fastq.gz) de 01_trimmomatic/, con detección automática de orientación de librería (-l A) y ejecución en paralelo en 4 hilos (-p 4).

```bash
for sample in AbrahamSimpson BartSimpson HomerSimpson LisaSimpson MaggieSimpson; do
    mkdir -p "05_salmon_quant/${sample}"
    salmon quant \
        -i 04_salmon_index \
        -l A \
        -1 "02_trimmomatic/${sample}_R1_paired.fastq.gz" \
        -2 "02_trimmomatic/${sample}_R2_paired.fastq.gz" \
        -p 4 \
        -o "05_salmon_quant/${sample}"
done
```
### Parámetros principales utilizados:

- `-i 04_salmon_index`: Ruta al índice de k-mers del transcriptoma de referencia.

- `-l A`: Detección automática del tipo y orientación de librería (strandedness).

- `-1` / `-2`: Archivos FASTQ comprimidos con las lecturas forward (R1_paired) y reverse (R2_paired) tras el recorte con Trimmomatic.

- `-p 4`: Número de hilos de procesador empleados en paralelo.

- `-o`: Directorio de salida por muestra (creado automáticamente por Salmon).
