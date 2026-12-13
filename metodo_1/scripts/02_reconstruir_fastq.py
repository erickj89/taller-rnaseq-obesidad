#!/usr/bin/env python3
"""Reconstrucción paired-end utilizada en el ejercicio RNA-seq simulado.

Adaptación ejecutable del bloque de reconstrucción recuperado del registro
original. Agrupa por identificador base, conserva /1 y /2 únicos, descarta
solo copias con el mismo identificador, secuencia y calidad, y comprueba la
sincronización de R1/R2. Nunca cambia los FASTQ originales.

Uso:
    python3 metodo_1/scripts/02_reconstruir_fastq.py --entrada '/ruta/a/Fastqs' \
        --salida resultados/fastq_corregidos
"""

import argparse
import gzip
from pathlib import Path

MUESTRAS = ("AbrahamSimpson", "HomerSimpson", "BartSimpson", "LisaSimpson", "MaggieSimpson")


def leer_fastq(archivo):
    with gzip.open(archivo, "rt") as f:
        while True:
            cabecera = f.readline()
            if not cabecera:
                break
            secuencia, separador, calidad = f.readline(), f.readline(), f.readline()
            if not calidad or not cabecera.startswith("@") or not separador.startswith("+"):
                raise ValueError(f"FASTQ incompleto o inválido: {archivo}")
            if len(secuencia.rstrip("\r\n")) != len(calidad.rstrip("\r\n")):
                raise ValueError(f"Longitud de secuencia y calidad distinta: {archivo}")
            nombre = cabecera.split()[0]
            if not nombre.endswith(("/1", "/2")):
                raise ValueError(f"No se puede identificar el extremo: {nombre}")
            yield nombre, (cabecera, secuencia, separador, calidad)


def reparar_muestra(entrada, salida, muestra):
    lecturas = {}
    duplicados_descartados = 0
    for r in (1, 2):
        for nombre, registro in leer_fastq(entrada / f"{muestra}_R{r}.fastq.gz"):
            id_base, extremo = nombre[:-2], nombre[-2:]
            pareja = lecturas.setdefault(id_base, {})
            if extremo in pareja:
                previo = pareja[extremo]
                if previo[1] != registro[1] or previo[3] != registro[3]:
                    raise ValueError(f"Duplicado con secuencia/calidad diferentes: {nombre}")
                duplicados_descartados += 1
            else:
                pareja[extremo] = registro

    incompletas = [identificador for identificador, par in lecturas.items()
                   if set(par) != {"/1", "/2"}]
    if incompletas:
        raise ValueError(f"{muestra}: {len(incompletas)} pares sin ambos extremos")

    salida.mkdir(parents=True, exist_ok=True)
    for r in (1, 2):
        with gzip.open(salida / f"{muestra}_R{r}.fastq.gz", "wt") as f:
            for pareja in lecturas.values():
                f.writelines(pareja[f"/{r}"])

    # Comprobación independiente de los dos ficheros ya escritos.
    ids = []
    for r in (1, 2):
        nombres = []
        for nombre, _ in leer_fastq(salida / f"{muestra}_R{r}.fastq.gz"):
            if not nombre.endswith(f"/{r}"):
                raise ValueError(f"{muestra}: orientación incorrecta en R{r}: {nombre}")
            nombres.append(nombre[:-2])
        ids.append(nombres)
    if ids[0] != ids[1] or len(ids[0]) != len(lecturas):
        raise ValueError(f"{muestra}: R1/R2 no están sincronizados")
    print(f"{muestra}: OK - {len(lecturas)} parejas; {duplicados_descartados} copias exactas retiradas")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entrada", required=True, type=Path, help="Carpeta con los FASTQ originales")
    parser.add_argument("--salida", required=True, type=Path, help="Carpeta separada para los FASTQ corregidos")
    args = parser.parse_args()
    if args.entrada.resolve() == args.salida.resolve():
        parser.error("La carpeta de salida debe ser distinta de la entrada para no sobrescribir datos")
    for muestra in MUESTRAS:
        reparar_muestra(args.entrada, args.salida, muestra)


if __name__ == "__main__":
    main()
