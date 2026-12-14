#!/bin/sh
# Run in hip8152/analysis with requirements.txt.
set -eu
export OPENBLAS_NUM_THREADS=1
python keck_reference.py
python keck_sampling.py
python cycle11_verify.py
