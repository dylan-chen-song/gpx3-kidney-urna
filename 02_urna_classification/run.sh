#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=4 POLARS_MAX_THREADS=3 PYTHONDONTWRITEBYTECODE=1
mode=${1:-verify}
case "$mode" in
 verify) python src/independent.py; python src/audit.py; exit 0 ;;
 plot) python figures/plot.py; exit 0 ;;
 fresh)
  DEST=${2:-"../GPX3_R345_rerun_$(date +%Y%m%d_%H%M%S)"}
  mkdir "$DEST"; mkdir "$DEST/figures"
  cp -R kit inputs src config.yaml requirements.txt run.sh "$DEST/"
  cp figures/plot.py "$DEST/figures/"
  touch "$DEST/.rerun"
  echo "Working directory $(cd "$DEST" && pwd)"
  exec bash "$DEST/run.sh" resume ;;
 resume) test -f .rerun || { echo 'Use fresh to create a new analysis first.'; exit 2; } ;;
 *) echo 'Usage: bash run.sh verify|plot|fresh [NEW_DIR]|resume'; exit 2 ;;
esac
mkdir -p qc results intermediate logs figures
exec > >(tee -a logs/run.log) 2>&1
export RAW=${RAW:-"$PWD/raw"}
date
python src/link_raw.py | tee qc/metadata_check.txt
python kit/check_inputs.py --raw "$RAW" | tee qc/check_inputs.txt
c++ -std=c++17 -O3 src/parse.cpp -lz -o parse
for part in geom knn score; do
 c++ -O3 -std=c++17 -ffp-contract=off -pthread -fPIC -shared "src/$part.cpp" -o "$part.so"
done
python src/split.py
python src/cosmx.py
python src/hamburg.py H1 H2 H3 H4 H5 H6 H7 H8 H9
python src/baseline.py
python src/geom.py
python src/extra_qc.py
python src/precision.py
python src/signatures.py C1 C2 C3 C4 E1 E2 E3 E4 W1 H1 H2
python src/validate_maps.py
python src/maps.py full
python src/classify.py primary
python src/signatures.py folds
python src/maps.py oof
python src/holdout.py
python src/local.py primary
python src/independent.py
python src/local.py sensitivity
python src/signatures.py C1:l C2:l C3:l C4:l E1:l E2:l E3:l E4:l W1:l
python src/maps.py sens
python src/maps.py legacy C1 C2 C3 C4 E1 E2 E3 E4 W1
python src/classify.py sensitivity
python src/summary.py
python figures/plot.py
python src/audit.py
date
