#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python centroid669.py
python cycle44_verify.py
