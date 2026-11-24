#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# one trial of a table-driven batch again, with the description of its wrong set:
#   tqv.sh <n> <ones> <trial> <seed> <cost/limit> <rule> [extra key=value ...]   (prints to stdout)
D=$STUDY/oneway/irr
source $D/runs/bin.sh
N=$1; DD=$2; T=$3; SEED=$4; X=$5; RULE=$6; shift 6
KD=$(python3 $D/pick_mix.py $N $DD $RULE) || { echo PICK_FAIL; exit 1; }
R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
echo "== n=$N ones=$DD trial=$T seed=$SEED x=$X $*"
$OSIM n=$N d=$DD trials=1 skip=$T threads=1 seed=$SEED iters=${ITERS:-1500} giveup=${GIVEUP:-250} kdist=$KD ratio=$R ge=1 verbose=1 "$@" 2>&1 | grep -v "^it " | sed 's/"kavg".*"trials"/ ... "trials"/; s/"fin_used".*"cyc_ok"/ ... "cyc_ok"/' 
