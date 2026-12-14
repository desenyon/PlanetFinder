#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python harps_survey.py
python cycle24_verify.py
