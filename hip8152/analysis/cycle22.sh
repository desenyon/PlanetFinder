#!/bin/sh
# From hip8152/analysis with requirements.txt. The raw directory is ignored.
set -eu
export OPENBLAS_NUM_THREADS=1
python toi669_inputs.py
python toi669_rv.py
python toi669_prediction.py
python toi669_sky.py
python toi669_light.py
python toi669_feros.py
python toi669_coverage.py
python cycle22_verify.py
