#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python extra669_coverage.py
python nirc2_gaia.py
python cycle31_verify.py
python nirc2_figure.py
