#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# one-way on real keys: subset pairs cut from the Ethereum snapshots.
#   real1.sh <out.jsonl> <partsdir> <first part> <last part> <side a|b> "<cost/limit ratios>" [extra key=value ...]
# <partsdir> holds the part files of a snapshot pair and their summary.txt (written by
# ../../twoway/fpdf/eth_split, see ../../twoway/fpdf/runs/eth_go_50d.sh). For every part, B is one snapshot's
# entries in that part (side b: the second snapshot, a: the first) and A is the entries both snapshots share,
# so A is a subset of B and Bob has to find that snapshot's own entries. The simulator reads the ids with
# keys= and builds every element's rows from a hash of its id. One run per part and ratio, seed 7000 + part.
D=$STUDY/oneway/irr
source $D/runs/bin.sh
OUT=$1; PARTS=$2; P0=$3; P1=$4; SIDE=$5; XS=$6; shift 6
for p in $(seq $P0 $P1); do
  read C A B < <(awk -v p=$p '!/^#/ && $1 == p {print $2, $3, $4}' $PARTS/summary.txt)
  [ -z "$B" ] && { echo "part $p is not in $PARTS/summary.txt"; exit 1; }
  if [ "$SIDE" = a ]; then DD=$A; else DD=$B; fi
  N=$((C + DD))
  KD=$(python3 $D/pick_mix.py $N $DD interp) || { echo PICK_FAIL; exit 1; }
  for X in $XS; do
    R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
    $OSIM keys=$(printf "%s/part_%03d.bin" $PARTS $p) keys_side=$SIDE trials=1 threads=1 seed=$((7000 + p)) \
      iters=${ITERS:-1500} giveup=${GIVEUP:-250} kdist=$KD ratio=$R one=1 "$@" >> $D/runs/$OUT
  done
done
echo "REAL1_DONE $OUT parts $P0-$P1 side $SIDE"
