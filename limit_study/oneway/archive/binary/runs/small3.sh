#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale: prior sensitivity (dscale), d estimation (dest), irregular column weights. seed 2, 16 trials
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
B="n=101000 d=1000 matrix=sc wfrac=0.1 trials=16 threads=1 seed=2 iters=4000 lazy=1 giveup=300 tag=small3"
for X in "dscale=0.8" "dscale=0.9" "dscale=1.1" "dscale=1.25" "dest=1"; do
  /tmp/cs/binary/bsim $B k=6 ratio=11.5 $X >> small3.jsonl
done
for KD in "4:0.5,8:0.5" "3:0.3,8:0.7" "5:0.5,7:0.5" "2:0.15,7:0.85"; do
  /tmp/cs/binary/bsim $B kdist=$KD ratio=11.25 >> small3.jsonl
done
