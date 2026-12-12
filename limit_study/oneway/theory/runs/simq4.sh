#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# finite-size check of the DE-optimised irregular q=4 mix (opt chain Q4), d=1K, damped and undamped
cd $STUDY/oneway/theory/runs
mkdir -p /tmp/cs/theory
[ -x /tmp/cs/theory/probe ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/theory/probe ../modq_probe.cpp -lpthread || exit 1
KD=${KD:-3:0.054,4:0.015,5:0.736,8:0.017,12:0.033,20:0.045,30:0.099}
for X in ${RUNS:-5.25:0.5 5.0:0.5 5.25:0}; do R=${X%:*}; DM=${X#*:}
/tmp/cs/theory/probe n=101000 d=1000 q=4 kdist=$KD ratio=$R damp=$DM trials=${TR:-6} threads=1 iters=500 seed=4 | sed "s/}$/,\"kdist\":\"$KD\",\"damp\":$DM}/" >> ../raw/simq4.jsonl
done
echo DONE
