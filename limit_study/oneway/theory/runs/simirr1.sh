#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# finite-size check of the DE-optimised irregular q=2 mix (intermediate design, opt chain A)
cd $STUDY/oneway/theory/runs
mkdir -p /tmp/cs/theory
[ -x /tmp/cs/theory/probe ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/theory/probe ../modq_probe.cpp -lpthread || exit 1
KD=2:0.171,3:0.091,5:0.548,6:0.031,20:0.032,30:0.126
for R in ${RATIOS:-9.0 8.6 9.2}; do
/tmp/cs/theory/probe n=101000 d=1000 q=2 kdist=$KD ratio=$R trials=6 threads=1 iters=400 seed=1 | sed "s/}$/,\"kdist\":\"$KD\"}/" | tee -a ../raw/simirr1.jsonl
done
