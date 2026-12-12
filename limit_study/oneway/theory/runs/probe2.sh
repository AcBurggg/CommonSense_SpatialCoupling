#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# scan 2: coupled binary sketch; uniform mod-3 / mod-4 sketches (n=101000, d=1000)
cd $STUDY/oneway/theory/runs || exit 1
mkdir -p /tmp/cs/ow && g++ -O3 -march=native -std=c++17 -o /tmp/cs/ow/probe ../modq_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
OUT=../raw/probe2.jsonl; : > $OUT
B="n=101000 d=1000 trials=12 threads=12 seed=2"
for K in 5 6 8; do for WF in 0.05 0.1; do for R in 9.0 9.5 10 10.5 11; do
  /tmp/cs/ow/probe $B q=2 k=$K matrix=sc wfrac=$WF ratio=$R iters=1500 >> $OUT
done; done; done
for K in 6 8 10; do for R in 5 5.5 6 6.5 7; do
  /tmp/cs/ow/probe $B q=4 k=$K ratio=$R iters=300 >> $OUT
done; done
for K in 5 6 8; do for R in 6 6.5 7 7.5 8; do
  /tmp/cs/ow/probe $B q=3 k=$K ratio=$R iters=300 >> $OUT
done; done
echo DONE
