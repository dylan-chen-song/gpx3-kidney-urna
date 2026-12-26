#!/bin/bash
set -euo pipefail
# Supply the directory of Calgary_GSE325587 and the FOV crosswalk.
if [ "$#" -ne 2 ]; then echo "Usage: bash reproduce.sh Calgary_GSE325587 fov_level_crosswalk.csv"; exit 1; fi
here="$(cd "$(dirname "$0")" && pwd)"
export CALGARY="$(cd "$1" && pwd)"
tmp="$(mktemp -d "$PWD/inside.XXXXXXXX")"
cp "$2" "$tmp/fov_level_crosswalk.csv"
cd "$tmp"
echo "$tmp"
for i in 1 2 3 4; do
 LC_ALL=C gzip -dc "$CALGARY"/*Slide${i}A_tx_file.csv.gz | LC_ALL=C grep -E ',"(GPX3|LRP2|SLC5A2|SLC5A12|SPP1|S100A6|PIEZO2|CD24|MTRNR2L1|IL11|MIF|NEAT1|HSPB1|VTN)",' > "$i.csv"
 "${PY_DATA:-python3}" "$here/ms.py" "$i" | "${PY_EDT:-python3}" "$here/ins.py" "$i"
done
"${PY_DATA:-python3}" "$here/summary.py"

