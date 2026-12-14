#!/bin/sh
# Run in hip8152/analysis. Live inventory is optional and separate from the replay.
set -eu
export OPENBLAS_NUM_THREADS=1
python followup_preflight.py "$@"
python timing_light.py
python cycle20_verify.py
