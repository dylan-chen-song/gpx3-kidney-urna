#!/bin/bash
set -euo pipefail
export BASE="$(cd "${BASE:-../GPX3_R345_TroutPy_v2}" && pwd -P)"
mkdir -p replicate/{intermediate/references,logs,qc}
cd replicate
for item in src config.yaml inputs plan.json score.so knn.so; do if [ ! -e "$item" ];then ln -s "../$item" .; fi;done
for x in ../intermediate/references/*_sample.npz;do if [ ! -f "intermediate/references/${x##*/}" ];then ln -s "../../$x" intermediate/references/; fi;done
for x in ../intermediate/{C?,E?,W?,H?};do
 p=${x##*/};mkdir -p "intermediate/$p"
 for filename in blocks.parquet exterior.npz n.npz y.npz; do if [ ! -f "intermediate/$p/$filename" ];then ln -s "../../$x/$filename" "intermediate/$p/";fi;done
done
export ASSIGN_SEED=73
bash ../train.sh >logs/trainall 2>&1 & a=$!
python src/maps.py 2 >logs/maps2 2>&1 & b=$!
wait "$a";wait "$b"
python src/states.py 2 >logs/states 2>&1
python src/fit.py 2 >logs/fit 2>&1
python src/rankcalc.py legacy >logs/rankcalc 2>&1
