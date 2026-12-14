#!/bin/sh
# Run in hip8152/analysis with requirements.txt. Allow 1.2 GB of scratch space.
set -eu
export OPENBLAS_NUM_THREADS=1
python spherex_fetch.py "$@"
python spherex_test.py
python cycle9_verify.py
