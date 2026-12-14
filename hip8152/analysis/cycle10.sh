#!/bin/sh
# Run in hip8152/analysis with requirements.txt. Allow 0.7 GB for the DES tile.
set -eu
export OPENBLAS_NUM_THREADS=1
python survey_coverage.py "$@"
python des_fetch.py
python des_images.py
python cycle10_verify.py
