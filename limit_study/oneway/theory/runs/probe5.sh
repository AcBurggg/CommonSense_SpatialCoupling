#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# scan 5: mod-4 with damping (undamped BP oscillates on counter graphs), small scale
cd $STUDY/oneway/theory/runs || exit 1
# stops a probe still running from an earlier scan (by name), then builds the probe when it is missing
pkill -f /tmp/cs/ow/probe; sleep 1
[ -x /tmp/cs/ow/probe ] || { mkdir -p /tmp/cs/ow && g++ -O3 -march=native -std=c++17 -o /tmp/cs/ow/probe ../modq_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }; }
OUT=../raw/probe5.jsonl; : > $OUT
B="n=101000 d=1000 trials=6 threads=6 seed=5 damp=0.5"
( for R in 6.0 6.5; do /tmp/cs/ow/probe $B q=4 k=8 ratio=$R iters=300; done > $OUT.a ) &
( for R in 5.0 5.5; do /tmp/cs/ow/probe $B q=4 k=8 matrix=sc wfrac=0.1 ratio=$R iters=500; done > $OUT.b ) &
wait
cat $OUT.a $OUT.b > $OUT; rm -f $OUT.a $OUT.b
echo DONE
