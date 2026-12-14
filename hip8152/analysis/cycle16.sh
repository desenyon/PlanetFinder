#!/bin/sh
# Run from hip8152/analysis with requirements.txt and PyArrow 21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python gaia_field_fetch.py
python gaia_field_test.py
python cycle16_verify.py
