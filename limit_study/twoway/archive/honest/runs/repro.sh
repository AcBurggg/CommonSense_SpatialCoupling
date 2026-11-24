#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
source $STUDY/twoway/archive/honest/runs/env.sh
F=$H/runs/repro.jsonl
for bin in $R3 $B; do
  run sym_s1 $F $bin $SYM seed=1 trials=2 threads=2 trace=1 &
  run asy_s1 $F $bin $ASY seed=1 trials=2 threads=2 trace=1
  wait
  run cbt_s1 $F $bin $CBT seed=1 trials=2 threads=4
done
echo ALLDONE
