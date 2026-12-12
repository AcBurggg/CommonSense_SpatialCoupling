#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-scale batch 1 (seed 51, 12 trials each): mixes A and B from the theory agent's optimiser
D=$STUDY/oneway/irr
KDA="2:0.171,3:0.091,5:0.548,6:0.031,20:0.032,30:0.126"
KDB="2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090"
bash $D/runs/p1.sh 51 12 "9.0" $KDA topup=0.02 giveup=100 iters=600
bash $D/runs/p1.sh 51 12 "9.0 8.85" $KDB topup=0.02 giveup=100 iters=600
bash $D/runs/p1.sh 51 12 "8.9" $KDA topup=0.02 giveup=100 iters=600
bash $D/runs/p1.sh 51 12 "8.7" $KDB topup=0.02 giveup=100 iters=600
echo BATCH1_DONE
