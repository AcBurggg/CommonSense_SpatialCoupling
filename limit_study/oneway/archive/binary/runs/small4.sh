#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale irregular column weights, 16 trials seed 2 (tuning)
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
B="n=101000 d=1000 matrix=sc wfrac=0.1 trials=16 threads=1 seed=2 iters=4000 lazy=1 giveup=300 tag=small4"
for C in "kdist=3:0.3,8:0.7 ratio=11" "kdist=3:0.3,8:0.7 ratio=10.75" "kdist=3:0.4,10:0.6 ratio=11" "kdist=2:0.2,8:0.8 ratio=11"; do
  /tmp/cs/binary/bsim $B $C >> small4.jsonl
done
