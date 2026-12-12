#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# mix N1 (first design with the repaired LP, DE threshold 8.383 = 1.036x): small scale, then paper scale
D=$STUDY/oneway/irr
N1="2:0.2054,3:0.3548,6:0.1272,8:0.1703,12:0.0087,16:0.0558,30:0.0657,50:0.0121"
bash $D/runs/q.sh n1s.jsonl $N1 101000 1000 96 61 "9.25 9.0 8.75"
bash $D/runs/q.sh n1p.jsonl $N1 1010000 10000 12 54 "8.55 8.50 8.45" topup=0.01
echo N1_DONE
