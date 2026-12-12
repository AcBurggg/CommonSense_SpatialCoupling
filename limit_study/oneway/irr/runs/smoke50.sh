#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# smoke test of the simulator at p = 1/2 (half of B different): the textbook mix 0.5 x^2 + 0.28 x^3 + 0.22 x^8
# has its peeling threshold at 1/0.938 = 1.066 of the limit
. $STUDY/oneway/irr/runs/bin.sh || exit 1   # builds the simulator when needed, sets $OSIM
for R in 2.08 2.20; do
  $OSIM n=200000 d=100000 trials=3 threads=1 seed=5 iters=800 giveup=150 kdist=2:0.5,3:0.28,8:0.22 ratio=$R ge=1 >> $STUDY/oneway/irr/runs/smoke50.jsonl
done
echo SMOKE_DONE
