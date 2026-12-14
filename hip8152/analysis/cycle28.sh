#!/bin/sh
# Run from hip8152/analysis. Use survey-requirements.txt with Python 3.12.
set -eu
export OPENBLAS_NUM_THREADS=1
python density_likelihood.py
python density_sample.py
python density_common.py
python cycle28_verify.py
