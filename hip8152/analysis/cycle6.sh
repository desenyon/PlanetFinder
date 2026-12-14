#!/bin/sh
# From hip8152/analysis with requirements.txt. Needs ~3.5 GB local disk.
set -eu
export OPENBLAS_NUM_THREADS=1
python gemini_fetch.py
python gemini_power.py
python gemini_pair.py
python gemini_fringe.py
python gemini_sensitivity.py
python gemini_sky.py
python cycle6_verify.py
