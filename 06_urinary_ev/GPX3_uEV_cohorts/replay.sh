#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${PYTHON:-python3}" code/prepare.py
"${RSCRIPT:-Rscript}" --vanilla code/models.R
"${PYTHON:-python3}" code/summary.py
"${PYTHON:-python3}" code/plot.py
"${PYTHON:-python3}" code/check.py
