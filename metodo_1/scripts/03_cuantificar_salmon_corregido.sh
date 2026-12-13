#!/usr/bin/env bash
# Repite la cuantificación paired-end sobre FASTQ reconstruidos.
# Uso: bash metodo_1/scripts/03_cuantificar_salmon_corregido.sh /ruta/al/indice_salmon
set -euo pipefail
if [[ $# -ne 1 ]]; then
  echo "Uso: bash metodo_1/scripts/03_cuantificar_salmon_corregido.sh /ruta/al/indice_salmon" >&2
  exit 2
fi
indice="$1"
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
[[ -d "$indice" ]] || { echo "No existe índice Salmon: $indice" >&2; exit 1; }
for muestra in AbrahamSimpson HomerSimpson BartSimpson LisaSimpson MaggieSimpson; do
  salmon quant \
    -i "$indice" \
    -l A \
    -1 "$repo/resultados/fastq_corregidos/${muestra}_R1.fastq.gz" \
    -2 "$repo/resultados/fastq_corregidos/${muestra}_R2.fastq.gz" \
    -p 4 \
    -o "$repo/resultados/salmon_corregido/$muestra"
done
