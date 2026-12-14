#!/bin/sh
# From hip8152/analysis with requirements.txt. Run in a fresh directory to refresh NASA.
set -eu
export OPENBLAS_NUM_THREADS=1
python survey_test.py
python cycle21_verify.py
