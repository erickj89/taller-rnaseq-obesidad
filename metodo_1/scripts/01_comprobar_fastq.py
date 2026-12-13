#!/usr/bin/env python3
"""Comprobaciones de los FASTQ originales del ejercicio RNA-seq.

Adaptación ejecutable de los bloques de Python conservados en
metodo_1/scripts/registro_original_terminal_fastq.txt. No modifica los archivos.

Uso:
    python3 metodo_1/scripts/01_comprobar_fastq.py --entrada '/ruta/a/Fastqs'
"""

import argparse
import gzip
from collections import Counter, defaultdict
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
                raise ValueError(f"Registro FASTQ incompleto o inválido: {archivo}")
            if len(secuencia.rstrip("\r\n")) != len(calidad.rstrip("\r\n")):
                raise ValueError(f"Longitudes de secuencia/calidad diferentes: {archivo}")
            nombre = cabecera.split()[0]
            if not nombre.endswith(("/1", "/2")):
                raise ValueError(f"Identificador sin sufijo /1 o /2: {nombre}")
            yield nombre, secuencia.strip(), calidad.strip()


def comprobar_muestra(entrada, muestra):
    por_id = defaultdict(Counter)  # Frecuencias de sufijos /1 y /2, NO de archivo R1/R2.
    por_nombre = defaultdict(list)
    listas = []
    for r in (1, 2):
        archivo = entrada / f"{muestra}_R{r}.fastq.gz"
        nombres = []
        for nombre, secuencia, calidad in leer_fastq(archivo):
            por_id[nombre[:-2]][nombre[-2:]] += 1
            por_nombre[nombre].append((secuencia, calidad))
            nombres.append(nombre)
        listas.append(nombres)

    patrones = Counter((c["/1"], c["/2"]) for c in por_id.values())
    parejas_sin_duplicados = sum(c == Counter({"/1": 1, "/2": 1}) for c in por_id.values())
    repetidos = [valores for valores in por_nombre.values() if len(valores) > 1]
    grupos_identicos = sum(len(set(v)) == 1 for v in repetidos)
    grupos_diferentes = sum(len(set(v)) != 1 for v in repetidos)
    copias_sobrantes = sum(len(v) - 1 for v in repetidos if len(set(v)) == 1)
    coincidencias_id_posicion = sum(
        a[:-2] == b[:-2] for a, b in zip(listas[0], listas[1])
    )
    print(f"\n{muestra}")
    print(f"  Registros: R1={len(listas[0])}; R2={len(listas[1])}")
    print(f"  Identificadores base: {len(por_id)}")
    print(f"  Sufijos (/1, /2): {dict(sorted(patrones.items()))}")
    print(f"  Parejas con una única copia de cada extremo: {parejas_sin_duplicados}")
    print(f"  Grupos duplicados idénticos: {grupos_identicos}; distintos: {grupos_diferentes}")
    print(f"  Registros extra exactamente repetidos: {copias_sobrantes}")
    print(f"  Coincidencias de ID por posición (sin validar sufijos): {coincidencias_id_posicion}")
    if len(listas[0]) != len(listas[1]) or grupos_diferentes:
        raise ValueError(f"Revisar manualmente las inconsistencias de {muestra}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entrada", required=True, type=Path, help="Carpeta con los diez FASTQ originales")
    args = parser.parse_args()
    for muestra in MUESTRAS:
        comprobar_muestra(args.entrada, muestra)


if __name__ == "__main__":
    main()
