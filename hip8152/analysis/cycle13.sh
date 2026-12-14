#!/bin/sh
# From hip8152/analysis. Remove cached query responses locally to refresh.
set -eu
export OPENBLAS_NUM_THREADS=1
python spacecraft_fetch.py
python legacy_epochs.py
python spacecraft.py
python cycle13_verify.py
