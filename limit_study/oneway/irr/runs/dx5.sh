#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# sparse rate (n/d = 101, 10,000 differences, mix P2, 8.40 rows per difference): the three recorded runs with
# a small wrong set (h3p.jsonl, seed 77, trials 6, 13, 18) again, with the erasure finish
D=$STUDY/oneway/irr
source $D/runs/bin.sh
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
for T in 6 13 18; do
  ( echo "== P2 n=1010000 d=10000 ratio 8.40 seed 77 trial $T"
    $OSIM n=1010000 d=10000 trials=1 skip=$T threads=1 seed=77 iters=800 giveup=150 kdist=$P2 ratio=8.40 ge=1 cyc=1 ef=1 verbose=1 2>&1 | grep -a -v "^it " | sed 's/"kavg".*"trials"/ ... "trials"/; s/"fin_used".*"cyc_ok"/ ... "cyc_ok"/' ) > $D/runs/dx5_$T.out 2>&1 &
done
wait
echo DX5_DONE
