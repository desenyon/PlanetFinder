#!/bin/sh
# From hip8152/analysis. Public observations absent from the first ESA index.
set -eu
export OPENBLAS_NUM_THREADS=1
python geneva36.py
python geneva36_checks.py
python cycle36_verify.py
