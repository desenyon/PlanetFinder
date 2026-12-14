#!/bin/sh
# Run from hip8152/analysis with the survey requirements.
set -eu
export OPENBLAS_NUM_THREADS=1
python sky42_archive.py
python shape_fetch.py
python sky42_test.py
python cycle42_verify.py
