#!/bin/sh
# Run from anywhere. Each mode rebuilds the independent C checker in a temporary directory.
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
    echo "python3 $flags"
    python3 $flags -m unittest discover -s . -p 'test_*.py'
done
