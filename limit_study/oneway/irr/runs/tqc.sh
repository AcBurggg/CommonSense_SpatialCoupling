#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# one run of a table-driven batch with the chain comparison:
#   tqc.sh <out.jsonl> <n> <ones> <trial> <seed> <cost/limit> <rule> [extra key=value ...]
D=$STUDY/oneway/irr
source $D/runs/bin.sh
OUT=$1; N=$2; DD=$3; T=$4; SEED=$5; X=$6; RULE=$7; shift 7
KD=$(python3 $D/pick_mix.py $N $DD $RULE) || { echo PICK_FAIL; exit 1; }
R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
$OSIM n=$N d=$DD trials=1 skip=$T threads=1 seed=$SEED iters=${ITERS:-1500} giveup=${GIVEUP:-250} kdist=$KD ratio=$R ge=1 cyc=1 ef=1 cmp=1 "$@" >> $D/runs/$OUT
