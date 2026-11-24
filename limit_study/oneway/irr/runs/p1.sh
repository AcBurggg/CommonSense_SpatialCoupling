#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper scale (n=1.01M, d=10K), uncoupled irregular one-bit sketch, osim with the hash-guided finish.
# usage: p1.sh SEED TRIALS "ratios" KD [extra args]
D=$STUDY/oneway/irr
bash $D/runs/build.sh || exit 1
SEED=$1; TR=$2; RATIOS=$3; KD=$4; shift 4
for R in $RATIOS; do
  /tmp/cs/irr/osim n=1010000 d=10000 trials=$TR threads=3 seed=$SEED iters=400 giveup=40 kdist=$KD ratio=$R "$@" >> $D/runs/p1.jsonl
done
echo P1_DONE
