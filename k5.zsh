#!/bin/zsh
set -eu
export KEPLER_SAMPLE=single
source .venv/bin/activate
total=$(python -c 'import kgather;print(len(kgather.targets()))')
R=results/k5
if [[ -z "${EXISTING_DOWNLOAD:-}" ]]; then
python kgather.py 0 $total >$R/get.log 2>&1 &
dl=$!
fi
mkdir -p "$R/peaks"
clang++ -std=c++17 -O3 -ffast-math -march=native -dynamiclib fold3.cpp -o "$R/fold.dylib"
python khunt.py 0 $total >$R/hunt.log 2>&1 &
scan=$!
for i in {1..8}; do
  th=$((i * 150))
  while [[ $(find $R/peaks -name '*.csv' | wc -l) -lt $th ]] && kill -0 $scan 2>/dev/null; do sleep 10; done
  python kvets.py >$R/vet$i.log 2>&1
  python khold.py "single$i" >$R/test$i.log 2>&1
done
if [[ -n "${dl:-}" ]]; then wait $dl; fi
wait $scan
python kvets.py >$R/vet9.log 2>&1
python khold.py single9 >$R/test9.log 2>&1
python kscreen.py >$R/screen.log 2>&1
