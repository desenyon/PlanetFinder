#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python emmi47.py
python vst47.py
python cycle47_verify.py
