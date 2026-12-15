# Cuantificar con Salmon
(Actividad2) monge@MSI:~/Actividad2$ salmon index -t Referencia.fasta -i indice_salmon
mkdir salmon
for i in $(cat muestras.txt); do ls ${i}*_R1.fastq.gz ${i}*_R2.fastq.gz; done

(Actividad2) monge@MSI:~/Actividad2$ for i in $(cat muestras.txt); do salmon quant -i indice_salmon -l A -1 $i*_R1.fastq.gz -2 $i*_R2.fastq.gz --validateMappings -p 4 -o salmon/$i; done

# Comprobar que se ha creado
(Actividad2) monge@MSI:~/Actividad2$ ls -l salmon/*/quant.sf 