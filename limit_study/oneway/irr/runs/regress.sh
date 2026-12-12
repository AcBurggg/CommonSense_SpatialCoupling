#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# regress.sh -- checks that an edit to osim.cpp or pick_mix.py did not change any result.
#
#   bash regress.sh          run the fixed set below and compare with regress_expected.txt
#   bash regress.sh record   write regress_expected.txt (only after a change that is meant to change results)
#
# The set is small (a minute or two, one thread) but goes through every part of the simulator: the one
# finishing step, the older chain of steps, the comparison of chains, a dense rate, "half different"
# without BP, and the mix lookup. Timing fields are left out of the comparison; everything else has to
# match to the last digit, on the same machine and compiler.
D=$STUDY/oneway/irr
BIN=$HOME/cs_bin
mkdir -p $BIN
g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o $BIN/osim_regress $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }

# run <|B|> <ones to find> <cost / limit> <seed> <trials> [simulator options ...]
run() {
  local N=$1 DD=$2 X=$3 SEED=$4 TR=$5; shift 5
  local KD R
  KD=$(python3 $D/pick_mix.py $N $DD interp) || { echo PICK_FAIL; exit 1; }
  R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
  $BIN/osim_regress n=$N d=$DD trials=$TR threads=1 seed=$SEED kdist=$KD ratio=$R "$@"
}

NEW=$(mktemp)
{
  echo "# one finishing step, n/d = 101"
  run 101000  1000 1.16  11 4 iters=1500 giveup=250 one=1
  echo "# fewer rows, so that the finishing steps have work: the older chain of steps"
  run 101000  1000 1.07  12 6 iters=1500 giveup=250 ge=1 cyc=1 ef=1
  echo "# the same, with every chain compared on the same BP result"
  run 101000  1000 1.10  13 4 iters=1500 giveup=250 ge=1 cyc=1 ef=1 cmp=1
  echo "# the chain before 2026-11-20 (flip search, elimination), n/d = 5"
  run  50000 10000 1.04  16 4 iters=1500 giveup=250 ge=1
  echo "# dense rate, n/d = 2.4, one finishing step"
  run  24000 10000 1.03  14 4 iters=1500 giveup=250 one=1
  echo "# dense rates with few rows: the older chain of steps, and every chain compared"
  run  30000 10000 1.02  17 6 iters=1500 giveup=250 ge=1 cyc=1 ef=1
  run  24000 10000 1.015 18 6 iters=1500 giveup=250 ge=1 cyc=1 ef=1 cmp=1
  echo "# half of B different: no BP at all, exact solving, 64 dense rows"
  run  20000 10000 1.02  15 4 iters=1 giveup=1 ef=3 ef_dense=64
  echo "# mix lookup"
  for nd in "2000000 1000000" "1500000 500000" "1100000 100000" "1010000 10000" "3963000 10000" "3500000 2500000"; do
    echo "$nd interp: $(python3 $D/pick_mix.py $nd interp)"
    echo "$nd next:   $(python3 $D/pick_mix.py $nd next)"
  done
} | sed -E 's/"[a-z_]*secs":(\[[^]]*\]|[0-9.eE+-]+),?//g' > $NEW

if [ "$1" = "record" ]; then
  cp $NEW $D/runs/regress_expected.txt
  echo "REGRESS_RECORDED $(grep -c . $NEW) lines"
elif diff $D/runs/regress_expected.txt $NEW > /dev/null; then
  echo "REGRESS_OK $(grep -c . $NEW) lines identical"
else
  echo "REGRESS_DIFF"
  diff $D/runs/regress_expected.txt $NEW | cut -c1-300 | head -20
fi
rm -f $NEW
