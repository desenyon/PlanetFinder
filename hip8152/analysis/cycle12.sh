#!/bin/sh
# Run in hip8152/analysis with requirements.txt. Keep KOA downloads local.
set -eu
export OPENBLAS_NUM_THREADS=1
python hires_fetch.py
python hires_lines.py
python cycle12_verify.py
