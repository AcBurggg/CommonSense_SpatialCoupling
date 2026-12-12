#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale (n=101000, d=1000): reliability of the irregular one-bit sketch with finish + top-up, 48 trials
D=$STUDY/oneway/irr
bash $D/runs/build.sh || exit 1
KDA="2:0.171,3:0.091,5:0.548,6:0.031,20:0.032,30:0.126"
KDB="2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090"
B="n=101000 d=1000 trials=48 threads=3 seed=31 iters=400 giveup=60"
for R in 9.75 9.5 9.25; do
  /tmp/cs/irr/osim $B kdist=$KDA ratio=$R topup=0.03 >> $D/runs/s1.jsonl
  /tmp/cs/irr/osim $B kdist=$KDB ratio=$R topup=0.03 >> $D/runs/s1.jsonl
done
echo S1_DONE
