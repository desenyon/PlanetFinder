#!/bin/sh
# Run from hip8152/analysis. Requires Poppler's pdftotext on PATH.
set -eu
export OPENBLAS_NUM_THREADS=1
command -v pdftotext >/dev/null
python spectroscopy38.py
python spectroscopy38_followup.py
python spectroscopy38_toi707.py
python cycle38_verify.py
