#!/bin/zsh
set -eu
export KEPLER_SAMPLE=single
source .venv/bin/activate
R=results/k5
N=$(python -c 'import kgather;print(len(kgather.targets()))')
# If the original queue times out while observations are still arriving, collect the remainder.
python kgather.py 0 "$N" > $R/retry.log 2>&1
python khunt.py 0 "$N" > $R/retryhunt.log 2>&1
python kvets.py > $R/retryvet.log 2>&1
python khold.py remainder > $R/retryhold.log 2>&1
python kscreen.py > $R/finalscreen.log 2>&1
python kinverted.py > $R/inverted_final.log 2>&1
python kaudit.py > $R/audit.log 2>&1
