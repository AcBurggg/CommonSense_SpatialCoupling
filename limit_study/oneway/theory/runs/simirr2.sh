#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# finite-size checks of the final opt-chain-A design (A3) at d=1K and d=10K
cd $STUDY/oneway/theory/runs
mkdir -p /tmp/cs/theory
[ -x /tmp/cs/theory/probe ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/theory/probe ../modq_probe.cpp -lpthread || exit 1
KD=${KD:-2:0.2026,3:0.1270,5:0.5135,8:0.0053,20:0.0176,30:0.1340}
for R in ${R1:-9.0 9.25 9.5}; do
/tmp/cs/theory/probe n=101000 d=1000 q=2 kdist=$KD ratio=$R trials=8 threads=1 iters=500 seed=2 | sed "s/}$/,\"kdist\":\"$KD\"}/" >> ../raw/simirr2.jsonl
done
for R in ${R2:-9.0 9.25}; do
/tmp/cs/theory/probe n=1010000 d=10000 q=2 kdist=$KD ratio=$R trials=3 threads=1 iters=600 seed=3 | sed "s/}$/,\"kdist\":\"$KD\"}/" >> ../raw/simirr2.jsonl
done
echo DONE
