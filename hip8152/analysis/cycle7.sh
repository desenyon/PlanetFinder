#!/bin/sh
# Run from hip8152/analysis using requirements.txt plus pyarrow==21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python field_fetch.py
python field_search.py
python field_images.py
python cycle7_verify.py
