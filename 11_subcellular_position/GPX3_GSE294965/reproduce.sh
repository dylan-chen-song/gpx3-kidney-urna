#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PY=${PY:-python3} TQDM_DISABLE=1
mkdir -p results summary
case "${1:-summary}" in
  rebuild)
    "${CXX:-clang++}" -O3 -std=c++17 -pthread sprawl.cpp -o sprawl
    "${CXX:-clang++}" -O3 -std=c++17 -shared -fPIC conditional.cpp -o libcompare.so
    "$PY" test_pipeline.py
    "$PY" validate_conditional.py
    "$PY" process.py || { rc=$?; if [ "$rc" != 2 ]; then exit "$rc"; fi; }
    "$PY" conditional.py
    "$PY" author.py
    ;;
  summary)
    "$PY" -c 'import process as p; p.sumup([s for s in p.meta.index if (p.out/(s+".done")).exists()])'
    ;;
  *) echo "Choose summary or rebuild"; exit 2;;
esac
"$PY" check.py
"$PY" aggregate.py
"$PY" report.py
Rscript figure.R
