#!/bin/bash
set -euo pipefail
# Run from the unpacked source directory. ROOT contains gpx3_spatial_data.
: "${ROOT:?Set ROOT to the absolute project path containing gpx3_spatial_data}"
PY=${PY:-python3}
mkdir -p stats/{C1,C2,C3,C4,E1,E2,E3,E4,W1}
"$PY" prepare.py
Rscript get.R
Rscript labels.R
ls cache/*/*.tx | sed 's,^cache/,,;s/\.tx$//' | LC_ALL=C sort >files
c++ -std=c++17 -O3 rawdup.cpp -o rawdup
gzcat "$ROOT"/gpx3_spatial_data/W*/*tx_file*gz | ./rawdup >W_dup.csv
"$PY" checkraw.py
"$PY" w_matrix.py
c++ -std=c++17 -O3 calc.cpp -o calc
./calc 10 1 <files
"$PY" aggregate.py
"$PY" robustness.py
"$PY" secondary.py
"$PY" checkw.py
for d in sensitivity strict; do
 ( mkdir -p "$d"; cd "$d"
 for n in cache files input.csv E.csv W.csv; do ln -s "../$n" "$n"; done
 mkdir -p stats/{C1,C2,C3,C4,E1,E2,E3,E4,W1}
 if [ "$d" = strict ]; then mode=3; else mode=2; fi
 ../calc 10 "$mode" < files
 "$PY" ../aggregate.py )
done
if [ -n "${WHEEL:-}" ];then
 "$PY" -c 'import hashlib,sys; assert hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest()=="f7849064d9f2f7daa283457ed640623bae96ef213463cdad1b7f29f71588920d"' "$WHEEL"
 unzip -qo "$WHEEL" -d wheel
 "$PY" validate.py
fi
