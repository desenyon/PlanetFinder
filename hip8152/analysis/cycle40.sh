#!/bin/sh
# Run from hip8152/analysis. Uses only public files, with no credentials.
set -eu
export OPENBLAS_NUM_THREADS=1
python toi707_gaia.py
python toi707_other.py
python cycle40_verify.py
