#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 POLARS_MAX_THREADS=4
case "${1:-verify}" in
 verify) python src/validate.py; python src/ledger.py; python src/check.py; exit ;;
 tables) python src/tables.py; python src/compact.py; python src/plots.py; python src/check.py; exit ;;
 fresh)
   export BASE="$(cd "${BASE:-../GPX3_R345_TroutPy_v2}" && pwd -P)"
   test -s "$BASE/intermediate/H1/0.npy"
   dest=${2:-../GPX3_allgenes_$(date +%Y%m%d_%H%M%S)}
   mkdir "$dest"; cp -R src inputs config.yaml plan.json requirements.txt run.sh train.sh replicate.sh "$dest/"
   mkdir -p "$dest"/{results,figures,logs,qc,intermediate/references};touch "$dest/.rerun"
   exec bash "$dest/run.sh" resume ;;
 resume) test -f .rerun || { echo 'Run fresh in a new directory first';exit 2; } ;;
 *) echo 'verify | tables | fresh [new directory] | resume'; exit 2 ;;
esac
export BASE="$(cd "${BASE:-../GPX3_R345_TroutPy_v2}" && pwd -P)"
export ASSIGN_SEED=12
for lib in knn score;do c++ -std=c++17 -O3 -fPIC -shared -ffp-contract=off -pthread src/$lib.cpp -o $lib.so;done
bash train.sh
python src/distance.py
python src/blocks.py
python src/maps.py 2
python src/maps.py 2.5
python src/states.py
python src/fit.py
python src/rankcalc.py
python src/power.py
bash replicate.sh
python src/ledger.py
python src/tables.py
python src/compact.py
python src/plots.py
python src/validate.py
python src/check.py
