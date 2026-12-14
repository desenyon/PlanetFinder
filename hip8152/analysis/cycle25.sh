#!/bin/sh
# The ASAS-SN curves are pinned in the cycle 22 manifest.
set -eu
export OPENBLAS_NUM_THREADS=1
python shape_fetch.py
python shape_profiles.py
python - <<'PY'
import csv
from toi669_inputs import check
with open("toi669.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["file"].startswith("sky"):
            check(row)
PY
python shape_harmonics.py
python cycle25_verify.py
