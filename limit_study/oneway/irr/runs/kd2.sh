#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# no BP at all (iters=1), every column unknown, optional dense rows: exact runs by total cost.
#   kd2.sh <out.jsonl> <n> <ones> <seed> <trials> "<sparse rows / limit>" [extra key=value ...]
D=$STUDY/oneway/irr
source $D/runs/bin.sh
OUT=$1; N=$2; DD=$3; SEED=$4; TR=$5; XS=$6; shift 6
KD=$(python3 $D/pick_mix.py $N $DD interp)
for X in $XS; do
  R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
  $OSIM n=$N d=$DD trials=$TR threads=${THREADS:-3} seed=$SEED iters=1 giveup=1 kdist=$KD ratio=$R ef=3 "$@" >> $D/runs/$OUT
done
echo "KD2_DONE $OUT $N $DD $*"
