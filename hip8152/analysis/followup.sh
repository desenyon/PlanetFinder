#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# Reuse the original public HIRES velocities, ESPRESSO headers and TOI catalog.
python - <<'PY'
import csv
from retrieve import raw, retrieve
raw.mkdir(exist_ok=True)
with open('sources.tsv') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row['file'] in ('polrv','toi.csv') or row['file'].endswith('.head') or (row['file'].startswith('hip_s') and row['file'].endswith('_tp.fits')):
            retrieve(row)
PY
python followup_fetch.py
python independent_flux.py
python independent_rv.py
python uves.py
python image_checks.py
python line_test.py
python location_trial.py
python qlp_check.py
python followup_verify.py
