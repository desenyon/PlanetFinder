#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python shape_fetch.py
python cool50.py
python cycle50_verify.py
