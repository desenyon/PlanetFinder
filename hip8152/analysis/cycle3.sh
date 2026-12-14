#!/bin/sh
# Start with the inputs and raw/template_rv.csv from cycle1.sh.
set -eu
export OPENBLAS_NUM_THREADS=1
python patrol_flux.py
python stellar.py
python epoch_overlap.py
python velocity_controls.py
python cycle3_verify.py
