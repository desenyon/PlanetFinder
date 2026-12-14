#!/bin/sh
# Run in hip8152/analysis after installing requirements.txt and pyarrow==21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python centroid_fetch.py
python transit_centroid.py
python centroid_shift.py
python epoch_spectra.py
python cycle8_verify.py
