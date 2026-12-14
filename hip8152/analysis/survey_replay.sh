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
case "${1:-survey}" in
    survey) stages="20 21 22 23 24 25 26 27" ;;
    followup) stages="28 29 30 31" ;;
    binary) stages="32" ;;
    spectra) stages="33" ;;
    legacy) stages="34" ;;
    cheops) stages="35" ;;
    geneva) stages="36" ;;
    velocities) stages="37" ;;
    eso) stages="38" ;;
    toi707) stages="39" ;;
    field707) stages="40" ;;
    eclipse707) stages="41" ;;
    red669) stages="42" ;;
    sky669) stages="43" ;;
    centroid669) stages="44" ;;
    compare669) stages="45" ;;
    vista669) stages="46" ;;
    optical) stages="47" ;;
    southern) stages="48" ;;
    speckle669) stages="49" ;;
    templates) stages="50" ;;
    all) stages="20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50" ;;
    *) printf 'Usage: sh survey_replay.sh [survey|followup|binary|spectra|legacy|cheops|geneva|velocities|eso|toi707|field707|eclipse707|red669|sky669|centroid669|compare669|vista669|optical|southern|speckle669|templates|all]\n' >&2; exit 2 ;;
esac
for stage in $stages; do
    printf '\nRunning cycle %s\n' "$stage"
    sh "cycle${stage}.sh"
    if [ "$stage" = 27 ]; then
        python toi669_figure.py
    elif [ "$stage" = 39 ]; then
        python toi707_figure.py
    fi
done
printf '\nVerified cycles %s.\n' "$stages"
