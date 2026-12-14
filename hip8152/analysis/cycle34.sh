#!/bin/sh
# From hip8152/analysis. Follow-up to the historical velocity surveys.
set -eu
export OPENBLAS_NUM_THREADS=1
python legacy_survey.py
python legacy_transit.py
python legacy_cheops.py
python legacy_velocity.py
python legacy_weights.py
python legacy_eccentric.py
python cycle34_verify.py
