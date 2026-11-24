#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the large recorded failures again, one trial each, with their wrong sets described (background, slow)
D=$STUDY/oneway/irr
source $D/runs/bin.sh
P1="2:0.2022,3:0.3463,6:0.1223,8:0.1765,16:0.0224,20:0.0634,30:0.0240,50:0.0224,100:0.0201,200:0.0003"
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
bash $D/runs/tqv.sh 1500000 500000 2 83 1.03 interp cyc=1 > $D/runs/dx2_a.out 2>&1 &
bash $D/runs/tqv.sh 3964000 10000 3 95 1.08 interp damp=0.5 cyc=1 > $D/runs/dx2_b.out 2>&1 &
( echo "== P2 n=10100000 d=100000 ratio 8.35 seed 56 trial 3"
  $OSIM n=10100000 d=100000 trials=1 skip=3 threads=1 seed=56 iters=1500 giveup=250 kdist=$P2 ratio=8.35 ge=1 cyc=1 verbose=1 2>&1 | grep -v "^it " ) > $D/runs/dx2_c.out 2>&1 &
( echo "== P1 n=10100000 d=100000 ratio 8.35 seed 56 trial 2"
  $OSIM n=10100000 d=100000 trials=1 skip=2 threads=1 seed=56 iters=1500 giveup=250 kdist=$P1 ratio=8.35 ge=1 cyc=1 verbose=1 2>&1 | grep -v "^it " ) > $D/runs/dx2_d.out 2>&1 &
wait
echo DX2_DONE > $D/runs/dx2_done.out
