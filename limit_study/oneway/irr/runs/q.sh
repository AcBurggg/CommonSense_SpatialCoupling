#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# generic one-way runner: q.sh <out.jsonl> <kdist> <n> <d> <trials> <seed> "<ratios>" [extra key=value ...]
D=$STUDY/oneway/irr
source $D/runs/bin.sh
OUT=$1; KD=$2; N=$3; DD=$4; TR=$5; SEED=$6; RATIOS=$7; shift 7
for R in $RATIOS; do
  $OSIM n=$N d=$DD trials=$TR threads=${THREADS:-3} seed=$SEED iters=800 giveup=150 kdist=$KD ratio=$R ge=1 "$@" >> $D/runs/$OUT
done
echo "Q_DONE $OUT"
