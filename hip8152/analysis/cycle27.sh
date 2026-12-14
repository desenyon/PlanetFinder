#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python gaia669_images.py
python cycle27_verify.py
