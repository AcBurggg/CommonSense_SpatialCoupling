#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# table-driven one-way runner:
#   tq.sh <out.jsonl> <n> <ones> <trials> <seed> "<cost/limit ratios>" <rule> [extra key=value ...]
# n = candidates on Bob's side (|B|); ones = what he has to find among them: |B \ A|, or |A| when more than
# half of B is different (he then decodes the common elements; the sketch and its cost are the same).
# The mix is looked up for the rate n/ones in mix_table.txt (pick_mix.py, rule interp or next).
D=$STUDY/oneway/irr
source $D/runs/bin.sh
OUT=$1; N=$2; DD=$3; TR=$4; SEED=$5; XS=$6; RULE=$7; shift 7
KD=$(python3 $D/pick_mix.py $N $DD $RULE) || { echo PICK_FAIL; exit 1; }
for X in $XS; do
  R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
  $OSIM n=$N d=$DD trials=$TR threads=${THREADS:-3} seed=$SEED iters=${ITERS:-1500} giveup=${GIVEUP:-250} kdist=$KD ratio=$R ge=1 "$@" >> $D/runs/$OUT
done
echo "TQ_DONE $OUT $N $DD"
