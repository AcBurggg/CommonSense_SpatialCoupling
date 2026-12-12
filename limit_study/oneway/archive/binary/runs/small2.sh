#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale, 16 trials: usage small2.sh SEED "k list" "ratios" [wfrac] [extra args]
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
S=$1; KS=$2; RS=$3; WF=${4:-0.1}; X=$5
for K in $KS; do for R in $RS; do
  /tmp/cs/binary/bsim n=101000 d=1000 matrix=sc k=$K wfrac=$WF ratio=$R trials=16 threads=1 seed=$S iters=4000 lazy=1 giveup=300 $X tag=small2 >> small2.jsonl
done; done
