#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python nirc2_stack.py
python nirc2_search.py
python nirc2_controls.py
python cycle30_verify.py
