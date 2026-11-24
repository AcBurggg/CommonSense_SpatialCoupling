#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-scale batch 2 (seed 52, 12 trials each): LP-optimised mixes C (max weight 30) and D (max weight 100)
D=$STUDY/oneway/irr
KDC="2:0.2110,3:0.2024,4:0.0002,5:0.3522,6:0.0313,8:0.0296,12:0.0246,16:0.0056,20:0.0481,30:0.0951"
KDD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
bash $D/runs/build.sh || exit 1
for R in 8.9 8.8; do
  for KD in $KDC $KDD; do
    /tmp/cs/irr/osim n=1010000 d=10000 trials=12 threads=3 seed=52 iters=800 giveup=150 kdist=$KD ratio=$R topup=0.02 >> $D/runs/p2.jsonl
  done
done
echo BATCH2_DONE
