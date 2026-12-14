#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python gaia669_fetch.py
python gaia669.py
python cycle26_verify.py
