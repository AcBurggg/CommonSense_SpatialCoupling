#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# leg-1 scan for the decode-then-forward idea: how many rows until Bob decodes all of B\A in one shot?
cd $STUDY/twoway/archive/df/runs || exit 1
mkdir -p /tmp/cs/df && g++ -O3 -march=native -std=c++17 -o /tmp/cs/df/probe ../df_probe.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
OUT=df_probe1.jsonl; : > $OUT
S="n=100000 dA=1000 dB=1000 trials=12 threads=6 seed=1"
for R in 12 14 16 18 20 24; do /tmp/cs/df/probe $S k=3 ratio=$R >> $OUT; done
for R in 12 14 16 18 20; do /tmp/cs/df/probe $S k=4 ratio=$R >> $OUT; done
for R in 14 16 18 20 24; do /tmp/cs/df/probe $S kdist=2:0.5,3:0.5 ratio=$R >> $OUT; done
AS="n=100000 dA=200 dB=2000 trials=12 threads=6 seed=1"
for R in 7 8 9 10 12; do /tmp/cs/df/probe $AS k=3 ratio=$R >> $OUT; done
for R in 6 7 8 9 10; do /tmp/cs/df/probe $AS k=4 ratio=$R >> $OUT; done
echo DONE
