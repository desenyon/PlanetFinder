#!/bin/sh
# Run from hip8152/analysis. The stage scripts keep archive data in ./raw.
set -eu
export OPENBLAS_NUM_THREADS=1
python - <<'PY'
from importlib.metadata import version
from pathlib import Path
for path in ["requirements.txt", "survey-requirements.txt"]:
    for line in Path(path).read_text().splitlines():
        if "==" in line:
            name, expected = line.split("==")
            actual = version(name)
            if actual != expected:
                raise RuntimeError(f"{name} requires {expected}, found {actual}")
print("Verified package versions.")
PY
for stage in 20 21 22 23 24 25 26 27; do
    printf '\nRunning cycle %s\n' "$stage"
    sh "cycle${stage}.sh"
done
python toi669_figure.py
printf '\nAll eight cycles passed. Rebuilt toi669_evidence.png.\n'
