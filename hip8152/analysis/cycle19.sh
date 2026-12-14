#!/bin/sh
# From hip8152/analysis with requirements.txt. Reuse local cycles 1 and 12 if present.
set -eu
export OPENBLAS_NUM_THREADS=1
python spectra_fetch.py
python hires_fetch.py
python track_test.py
python cycle19_verify.py
