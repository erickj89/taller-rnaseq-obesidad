
# 1. Creamos un entorno con los programas que vamos a utilizar, como fastqc, fastp, multiqc...

conda create -n Actividad2 -c bioconda -c conda-forge -c defaults -c r fastqc fastp multiqc bwa samtools=1.19 unicycler htslib openjdk=17 bandage quast qualimap prokka bakta

# 2. Activamos el entorno conda que acabamos de crear

conda activate Actividad2

###### CONTROL DE CALIDAD ######

# 4. En esta primera parte de control de calidad y filtrado, vamos a comenzar creando las carpetas que necesitaremos en un primer momento:

 mkdir -p Quality/Raw Quality/Filtered Trimmed

# 5. Realizamos el control de calidad con FastQC:

fastqc --help

fastqc *fastq.gz --outdir Quality/Raw/ -t 32

# Todo lo que termina en fast1.gz y el output es en la carpeta

# Muy buena calidad por lo que no hace falta hacer fastp.

# 6. Podemos generar un informe resumen de los pasos que hemos realizado con multiqc:

multiqc .

## Se realiza bucle

ls *fastq.gz | cut -d _ -f 1 | sort -u > muestras.txt

# 7. Crear el índice de HISAT2 a partir de Referencia, y los ficheros resultantes se llaman Referencia.*.ht2 .
# Genera ocho ficheros Referencia.1.ht2 a Referencia.8.ht2.
# Permite buscar rápidamente en qué posición del genoma encaja cada lectura, sin recorrer la secuencia completa cada vez.

 hisat2-build -p 4 Referencia.fasta Referencia

# Después, hisat2 -x Referencia carga esos ficheros. El índice se crea una sola vez y se reutiliza para todas las muestras.

# El bucle alinea las lecturas de cada muestra contra la referencia y guarda un fichero SAM por muestra.
for i in $(cat muestras.txt); do hisat2 -x Referencia -1 $i*R1* -2 $i*R2* -S SAM/$i.sam; done

# 8. Conversión de SAM a BAM
## El mapeo nos va a generar unos ficheros SAM donde se almacena la información del análisis, no obstante suelen ser ficheros pesados, por lo que conviene convertirlos a formato BAM para mejor eficiencia (visual y analítica).
# convertir a bam -Sb, se introduce sam y devuelve bam
mkdir BAM
for i in $(cat muestras.txt); do samtools view -Sb SAM/$i.sam --threads 32 -o BAM/$i".bam"; done

## Además, se recomienda ordenarlo con la función 'sort' de samtools para ordenar las lecturas que sean similares, justamente para esa optimización computacional.
# se guarda en la carpte mapped filtered ya que están ordenadas las lecturas
for i in $(cat muestras.txt); do samtools sort BAM/$i*bam -o BAM/Sorted/$i"_sorted.bam"; done

## 9. Evaluar la calidad del mapeo, para verificar que es correcto.  CALIDAD DEL MAPEO

mkdir BAM/Sorted/Quality
for i in $(cat muestras.txt); do qualimap bamqc -bam BAM/Sorted/$i"_sorted.bam" -outdir BAM/Sorted/Quality/$i; done

## O hacer un análisis que unifique en un informe todas las muestras a analizar. Para ello, hay que crear un archivo en el que indiquemos, un elemento por línea, las muestras y la ubicación completa de los ficheros bams que hemos utilizados anteriormente (separación por tabulación).
qualimap multi-bamqc -d MultiR.txt -r

multiqc /home/monge/Actividad2/BAM/Sorted/Quality -o multiqc_out
