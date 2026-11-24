#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# scan 3: does BP's soft output rank every true element inside the top c*l candidates, even when BP itself fails?
cd $STUDY/oneway/theory/runs || exit 1
mkdir -p /tmp/cs/ow && g++ -O3 -march=native -std=c++17 -o /tmp/cs/ow/probe ../modq_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
OUT=../raw/probe3.jsonl; : > $OUT
B="n=101000 d=1000 trials=12 threads=12 seed=3 iters=150"
for K in 3 4 5 6; do for R in 8.5 9 9.5 10 10.5 11 11.5; do
  /tmp/cs/ow/probe $B q=2 k=$K ratio=$R >> $OUT
done; done
echo DONE
