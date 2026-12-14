#!/bin/sh
# Run in hip8152/analysis using the pinned environment.
set -eu
export OPENBLAS_NUM_THREADS=1
python spectra_fetch.py
python blend.py
python rotation.py
python companion_catalogs.py
python cycle4_verify.py
