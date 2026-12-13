#!/bin/zsh
set -eu
export KEPLER_SAMPLE=extended
source .venv/bin/activate
N=$(python -c 'import kgather;print(len(kgather.targets()))')
R=results/k6
clang++ -std=c++17 -O3 -ffast-math -march=native -dynamiclib fold3.cpp -o "$R/fold.dylib"
python khunt.py 0 $N >$R/hunt.log 2>&1 &
scan=$!
for i in {1..3}; do
  th=$((i * 160))
  while [[ $(find $R/peaks -name '*.csv' | wc -l) -lt $th ]] && kill -0 $scan 2>/dev/null; do sleep 10; done
  python kvets.py >$R/vet$i.log 2>&1
  python khold.py "extended$i" >$R/test$i.log 2>&1
done
wait $scan
python kvets.py >$R/vet4.log 2>&1
python khold.py extended4 >$R/test4.log 2>&1
python kscreen.py >$R/screen.log 2>&1
