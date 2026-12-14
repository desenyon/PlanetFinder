#!/bin/sh
# Run from hip8152/analysis with the pinned survey environment.
set -eu
export OPENBLAS_NUM_THREADS=1
python gaia669_epoch_inputs.py
python gaia669_orbit.py
python gaia669_calcium.py
python gaia669_xp.py
python gaia669_blends.py
python cycle33_verify.py
