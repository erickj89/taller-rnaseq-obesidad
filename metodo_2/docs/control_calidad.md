# Control de calidad

[← Volver al README](../README.md)

## Objetivo

Evaluar la calidad de las lecturas antes y después del filtrado, eliminar adaptadores y bases de baja calidad, y comprobar que los datos son adecuados para el alineamiento.

## Procedimiento

Todo el procesado se realizó en Ubuntu (WSL) con el entorno de conda `Tema4` de la asignatura, desde la carpeta `~/Actividad_RNAseq`.

### 1. Control de calidad inicial con FastQC

FastQC evalúa las lecturas originales (R1 y R2 de cada muestra) con 10 módulos: calidad por base, contenido GC, adaptadores, duplicación, etc.

```bash
fastqc *fastq.gz --outdir Quality/Raw/ -t 32
```

### 2. Lista de muestras

Se crea `muestras.txt` a partir de los nombres de los FASTQ. Lo usan todos los bucles posteriores.

```bash
ls *fastq.gz | cut -d _ -f 1 | sort -u > muestras.txt
```

Resultado: `AbrahamSimpson`, `BartSimpson`, `HomerSimpson`, `LisaSimpson`, `MaggieSimpson`.

### 3. Filtrado con fastp

```bash
for i in $(cat muestras.txt); do fastp --in1 $i*R1* --in2 $i*R2* --out1 Trimmed/$i"_R1_filtered.fastq.gz" --out2 Trimmed/$i"_R2_filtered.fastq.gz" --detect_adapter_for_pe --cut_front --cut_tail --cut_window_size 12 --cut_mean_quality 30 --length_required 35 --json Trimmed/$i.json --html Trimmed/$i.html --thread 4; done
```

| Parámetro | Función |
|---|---|
| `--detect_adapter_for_pe` | Detecta adaptadores por el solapamiento entre R1 y R2 |
| `--cut_front` / `--cut_tail` | Recorta bases de baja calidad en los extremos |
| `--cut_window_size 12` | Ventana deslizante de 12 pb para evaluar la calidad |
| `--cut_mean_quality 30` | Calidad media mínima de la ventana (Q30) |
| `--length_required 35` | Descarta las lecturas de menos de 35 pb tras el recorte |

### 4. Segundo control de calidad e informe conjunto

```bash
fastqc Trimmed/*fastq.gz --outdir Quality/Filtered/ --threads 4
multiqc .
```

MultiQC reúne en un único informe los resultados de FastQC (antes y después del filtrado) y de fastp.

## Resultados

| Muestra | Grupo | Pares de lecturas | Superan fastp | Bases ≥ Q30 | % GC | Adaptador recortado | Duplicación |
|---|---|---|---|---|---|---|---|
| Abraham | Obeso 1 | 1.320 | 100 % | 94,2 % | 46,1 | 13,3 % | 0 % |
| Homer | Obeso 1 | 1.320 | 100 % | 94,2 % | 46,0 | 13,7 % | 0 % |
| Bart | Normopeso | 1.328 | 100 % | 94,3 % | 46,3 | 14,5 % | 0 % |
| Lisa | Normopeso | 1.320 | 100 % | 93,9 % | 46,3 | 17,4 % | 0 % |
| Maggie | Normopeso | 1.328 | 100 % | 94,1 % | 46,0 | 15,0 % | 0 % |

* **Calidad excelente:** Phred ≈ 36 a lo largo de toda la lectura (≈ 1 error cada 4.000 bases).
* **Ninguna lectura descartada** por fastp. Solo se recortó adaptador en el 13-17 % de las lecturas, porque muchos fragmentos son más cortos que la lectura de 151 pb (pico de inserto ≈ 145-157 pb).
* **Profundidad muy baja** (≈ 1.320 pares por muestra), propia de datos simulados. Es una limitación del análisis.

> En la tabla *General Statistics* de MultiQC el número de lecturas aparece como `0.0M` porque se expresa en millones; no significa que los ficheros estén vacíos.

### Calidad por posición

![Calidad media por posición](../resultados/figuras/fastqc_mean_quality_scores.png)

Las 20 líneas (5 muestras × R1/R2 × antes/después del filtrado) se superponen en torno a Q36, dentro de la zona verde. No se observa la caída de calidad al final de la lectura típica de los datos reales.

### Resumen de los módulos de FastQC

![Status Checks de FastQC](../resultados/figuras/fastqc_status_checks.png)

Siete de los diez módulos pasan en todos los ficheros. Los tres con avisos o fallos tienen explicación conocida y no requieren ninguna acción:

| Módulo | Estado | Explicación |
|---|---|---|
| Contenido GC por secuencia | Falla / aviso | FastQC espera la distribución en campana de un genoma completo; las lecturas proceden de solo 37 genes, cada uno con su propio contenido en GC |
| Distribución de longitud | Aviso (solo filtrados) | Consecuencia del recorte de adaptadores: las lecturas ya no miden todas 151 pb |
| Secuencias sobrerrepresentadas | Aviso | La más frecuente es la cola poli-A del ARN mensajero (≤ 0,5 %); el resto son fragmentos de los genes del panel |

### Contenido GC

![Contenido GC por secuencia](../resultados/figuras/fastqc_gc_content.png)

La distribución es ancha e irregular, con un pico principal en torno al 40-45 % y otro menor hacia el 52 %. El pequeño pico en el 0 % corresponde a lecturas de cola poli-A. Las cinco muestras presentan exactamente la misma distribución y no aparece ningún pico anómalo, lo que descarta contaminación.

## Conclusión

Los datos tienen buena calidad y son homogéneos entre muestras y grupos. No hay diferencias técnicas entre Obeso 1 y Normopeso. Para el alineamiento se usan los FASTQ filtrados de la carpeta `Trimmed/`.
