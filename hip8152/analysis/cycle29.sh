#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python extra669_inputs.py
python extra669_spectra.py
python extra669_velocity.py
python extra669_ir.py
python cycle29_verify.py
