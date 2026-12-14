#!/bin/sh
# Run in hip8152/analysis with requirements.txt and pyarrow 21.0.0.
set -eu
export OPENBLAS_NUM_THREADS=1
python widefield_fetch.py
python widefield.py
python neighbor_test.py
python neighbor_pixels.py
python cycle15_verify.py
