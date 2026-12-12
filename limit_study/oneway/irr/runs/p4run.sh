#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-scale batch 4 (seed 54, 12 trials each): mix E pushed lower, with the codeword repair and top-up
D=$STUDY/oneway/irr
KDE="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
[ -x /tmp/cs/irr/osim2 ] || g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim2 $D/osim.cpp -lpthread
run() { /tmp/cs/irr/osim2 n=1010000 d=10000 trials=12 threads=3 seed=54 iters=800 giveup=150 kdist=$1 ratio=$2 topup=0.01 >> $D/runs/p4.jsonl; echo "done $2"; }
run $KDE 8.65
run $KDE 8.6
run $KDE 8.55
echo BATCH4_DONE
