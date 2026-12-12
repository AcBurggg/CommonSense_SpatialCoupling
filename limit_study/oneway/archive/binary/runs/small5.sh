#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale: irregular 3/8 column weights confirmed on fresh seed 777, 16 trials
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
B="n=101000 d=1000 matrix=sc wfrac=0.1 trials=16 threads=1 seed=777 iters=4000 lazy=1 giveup=300 tag=small5"
for C in "kdist=3:0.3,8:0.7 ratio=11" "kdist=3:0.3,8:0.7 ratio=10.75" "kdist=3:0.3,8:0.7 ratio=11.25"; do
  /tmp/cs/binary/bsim $B $C >> small5.jsonl
done
