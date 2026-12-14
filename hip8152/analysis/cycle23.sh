#!/bin/sh
# From hip8152/analysis with requirements.txt, as for the survey screen.
set -eu
export OPENBLAS_NUM_THREADS=1
python -c 'from survey_inputs import load; load()'
python keck_common.py
python keck_calcium.py
python cycle23_verify.py
