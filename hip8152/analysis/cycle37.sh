#!/bin/sh
# Public DACE spectroscopy search. Run from hip8152/analysis.
set -eu
export OPENBLAS_NUM_THREADS=1
python spectroscopy37.py
python cycle37_verify.py
