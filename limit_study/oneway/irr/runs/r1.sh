#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# mix R1 (repaired LP, weight-3 share capped at mix E's level; DE threshold 8.407 = 1.039x): small scale
D=$STUDY/oneway/irr
R1="2:0.2029,3:0.2728,4:0.1721,8:0.1756,12:0.0925,30:0.0758,50:0.0083"
bash $D/runs/q.sh r1s.jsonl $R1 101000 1000 96 61 "9.25 9.0 8.75"
echo R1_DONE
