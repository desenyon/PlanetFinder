#!/bin/sh
# From hip8152/analysis. Public TESS and Gaia catalog products only.
set -eu
export OPENBLAS_NUM_THREADS=1
python toi707_events.py
python toi707_edges.py
python toi707_pixels.py
python cycle39_verify.py
