#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# finite-graph check of the integer-counter uniform BP DE threshold (q=16 ~ integer at these loads)
cd $STUDY/oneway/theory/runs
mkdir -p /tmp/cs/theory
[ -x /tmp/cs/theory/probe ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/theory/probe ../modq_probe.cpp -lpthread || exit 1
for R in 5.0 5.5; do for D in 0 0.5; do
/tmp/cs/theory/probe n=101000 d=1000 q=16 k=8 ratio=$R trials=4 threads=1 iters=300 damp=$D seed=1 | tee -a ../raw/simcheck1.jsonl
done; done
