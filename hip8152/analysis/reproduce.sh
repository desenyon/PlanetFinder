#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p results
python retrieve.py
python bg.py
python phot.py
python checks.py
python pixel.py
python local.py
python spatial_test.py
python robust_rv.py
python activity.py
python cheops.py
python validate.py hip short 500000 201 10 main
python validate.py hip short 250000 101 3 main
python validate.py hip short 500000 601 10 hobson
for variant in tic no3 weak none red sap; do
    python validate.py hip short 250000 301 3 "$variant"
done
for variant in palomar wiyn; do
    python validate.py hip short 500000 501 4 "$variant"
done
for planet in inner outer; do
    python validate.py 5034 "$planet" 250000 201 6 main
done
python validate.py 5034 outer 100000 101 1 main
for variant in weak none red sap; do
    python validate.py 5034 outer 200000 401 3 "$variant"
done
python summarize.py
python verify.py
