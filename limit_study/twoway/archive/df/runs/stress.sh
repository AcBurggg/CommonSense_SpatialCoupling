#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small-scale stress gate: n=20000, dA=dB=200, seeds 5 and 6, 64 trials each
source $STUDY/twoway/archive/df/runs/env.sh
build
OUT=$D/runs/stress.jsonl
CFG="$1"; TAG=$2
for S in 5 6; do
  run stress_${TAG}_s$S $OUT n=20000 dA=200 dB=200 $CFG trials=64 threads=3 seed=$S
done
