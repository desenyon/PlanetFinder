#!/bin/sh
# From hip8152/analysis with requirements.txt and PyArrow 21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python track_archives.py
python gaia_tracks.py
python cycle18_verify.py
