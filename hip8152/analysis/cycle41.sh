#!/bin/sh
# From hip8152/analysis. Fetch the archive data if needed.
set -eu
export OPENBLAS_NUM_THREADS=1
python toi707_chiron.py
python toi707_eclipse.py
python toi707_wings.py
python cycle41_verify.py
