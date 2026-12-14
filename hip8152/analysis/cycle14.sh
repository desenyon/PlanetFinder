#!/bin/sh
# Run in hip8152/analysis with requirements.txt and gzip.
set -eu
export OPENBLAS_NUM_THREADS=1
python feros_fetch.py
python feros_pair.py
python cycle14_verify.py
