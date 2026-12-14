#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python south48.py
python cycle48_verify.py
