### 2. Cuantificación con Salmon

Salmon estima la abundancia de cada transcrito a partir de las lecturas, sin necesidad de generar antes los BAM.

**Crear el índice a partir de la referencia**

```bash
salmon index -t Referencia.fasta -i indice_salmon
```

**Crear la carpeta de resultados y comprobar los ficheros de cada muestra**

```bash
mkdir salmon
for i in $(cat muestras.txt); do ls ${i}*_R1.fastq.gz ${i}*_R2.fastq.gz; done
```

**Cuantificar cada muestra**

```bash
for i in $(cat muestras.txt); do
  salmon quant -i indice_salmon -l A \
    -1 $i*_R1.fastq.gz -2 $i*_R2.fastq.gz \
    --validateMappings -p 4 -o salmon/$i
done
```

| Opción | Descripción |
|--------|-------------|
| `-i` | Índice de Salmon creado en el paso anterior |
| `-l A` | Detecta automáticamente el tipo de librería |
| `-1` / `-2` | Lecturas pareadas R1 y R2 |
| `--validateMappings` | Valida los mapeos para una cuantificación más precisa |
| `-p 4` | Número de hilos |
| `-o` | Carpeta de salida por muestra |

**Comprobar que se han generado los resultados**

```bash
ls -l salmon/*/quant.sf
```

Cada muestra genera un fichero `quant.sf` con la abundancia de cada transcrito. Las columnas principales son `Name`, `Length`, `EffectiveLength`, `TPM` y `NumReads`.
