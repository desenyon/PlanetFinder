#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python gem49_power.py
python gem49_fringe.py
python gem49_controls.py
python cycle49_verify.py
