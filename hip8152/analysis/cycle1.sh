#!/bin/sh
# From hip8152/analysis. Run inventory.py separately to refresh the live searches.
set -eu
export OPENBLAS_NUM_THREADS=1
python - <<'PY'
from retrieve import raw, retrieve
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
raw.mkdir(exist_ok=True)
with open('sources.tsv') as f:
    inputs=[r for r in csv.DictReader(f,delimiter='\t')
            if r['file'].endswith('.head') or r['file']=='polrv']
with ThreadPoolExecutor(3) as pool:
    list(pool.map(retrieve,inputs))
for row in inputs:
    if sha256((raw/row['file']).read_bytes()).hexdigest()!=row['sha256']:
        raise ValueError(row['file'])
PY
python spectra_fetch.py
python template_velocity.py
python spectral_tests.py
python cheops_epochs.py
