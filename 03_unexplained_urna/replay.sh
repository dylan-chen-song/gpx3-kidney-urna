#!/usr/bin/env bash
# Refit the diffusion model and rerank from the included point calls. No upstream data needed.
set -euo pipefail
cd "$(dirname "$0")"
origin="$(pwd -P)"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 POLARS_MAX_THREADS=4 ASSIGN_SEED=12
dest=${1:-../GPX3_refit_$(date +%Y%m%d_%H%M%S)}
mkdir "$dest";cd "$dest"
mkdir -p results qc figures replicate/qc
for home in . replicate;do
 for item in inputs config.yaml src plan.json;do ln -s "$origin/$item" "$home/$item";done
 for p in C{1..4} E{1..4} W1 H{1..9};do
  d="$home/intermediate/$p";mkdir -p "$d"
  for f in blocks.parquet exterior.npz n.npz y.npz;do test -s "$origin/intermediate/$p/$f";ln -s "$origin/intermediate/$p/$f" "$d/";done
  for v in "$origin/$home/intermediate/$p"/calls*.npz;do test -s "$v";ln -s "$v" "$d/";done
 done
done
python src/fit.py
python src/rankcalc.py
(cd replicate;export ASSIGN_SEED=73;python src/fit.py 2;python src/rankcalc.py legacy)
python src/power.py
python src/tables.py
python src/compact.py
python src/plots.py
python src/validate.py
python - "$origin" <<'PY'
import pandas as pd, sys
for f in ['all_leaderboards','by_unit_legacy','by_unit_seed73','by_unit_grid2','by_unit_grid25']:
 name='results/'+f+'.parquet'
 pd.testing.assert_frame_equal(pd.read_parquet(name),pd.read_parquet(sys.argv[1]+'/'+name),check_exact=False,rtol=1e-10,atol=1e-13)
 print(f,'PASS')
PY
