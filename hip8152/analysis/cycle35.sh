#!/bin/sh
# Run from hip8152/analysis. Independent CHEOPS measurements.
set -eu
export OPENBLAS_NUM_THREADS=1
python coverage35.py
python coverage35_physics.py
python coverage35_stress.py
python cycle35_verify.py
