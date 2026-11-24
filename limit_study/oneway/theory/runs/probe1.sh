#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# first scan: binary (q=2) sketch, uniform matrix, small scale (n=101000, d=1000)
cd $STUDY/oneway/theory/runs || exit 1
mkdir -p /tmp/cs/ow && g++ -O3 -march=native -std=c++17 -o /tmp/cs/ow/probe ../modq_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
OUT=../raw/probe1.jsonl; : > $OUT
for K in 3 4 5 6; do
  for R in 9.0 9.5 10 10.5 11 12 13 14; do
    /tmp/cs/ow/probe n=101000 d=1000 q=2 k=$K ratio=$R trials=12 threads=12 iters=300 seed=1 >> $OUT
  done
done
echo DONE
