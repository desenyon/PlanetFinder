#!/bin/sh
# Run in hip8152/analysis with requirements.txt and pyarrow==21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python scan_fetch.py
python gaia_scan.py
python outer_gaia.py
python scan_ground.py
python cycle5_verify.py
