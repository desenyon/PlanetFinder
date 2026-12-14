#!/bin/sh
# Run from hip8152/analysis with requirements.txt and PyArrow 21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python rave_fetch.py
python rave_velocity.py
python rave_lines.py
python cycle17_verify.py
