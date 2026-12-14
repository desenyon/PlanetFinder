#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python compare669.py
python cycle45_verify.py
