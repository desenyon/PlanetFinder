#!/bin/sh
# Run from hip8152/analysis with the pinned Python environment.
set -eu
export OPENBLAS_NUM_THREADS=1
python shape_fetch.py
python density_likelihood.py
python moving669_scan.py
python moving669_recovery.py
python moving669_bias.py
python moving669_alternatives.py
python moving669_eclipse.py
python moving669_external.py
python moving669_raw.py
python moving669_red.py
python moving669_stress.py
python moving669_rotation.py
python moving669_rotating_eclipse.py
python moving669_holdout.py
python cycle32_verify.py
