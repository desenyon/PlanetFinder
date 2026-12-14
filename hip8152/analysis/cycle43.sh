#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python shape_fetch.py
python sky43.py
python cycle43_verify.py
