#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python vista46_fit.py
python cycle46_verify.py
