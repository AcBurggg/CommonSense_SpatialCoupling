#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# other difference rate: n/d = 21 (limit 5.80 bits per unique element), mix from the design run at n/d = 21, NOTES.md (DE threshold 6.27 = 1.081x)
D=$STUDY/oneway/irr
mkdir -p /tmp/cs/irr
g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim4 $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
KG="2:0.3428,3:0.2505,5:0.1609,6:0.0706,8:0.0672,12:0.0143,16:0.0185,20:0.0481,30:0.0171,50:0.0098,100:0.0003"
for R in 6.55 6.45 6.40; do
  /tmp/cs/irr/osim4 n=210000 d=10000 trials=12 threads=3 seed=71 iters=800 giveup=150 kdist=$KG ratio=$R ge=1 topup=0.01 >> $D/runs/g1.jsonl
done
for R in 7.1 6.9 6.7; do
  /tmp/cs/irr/osim4 n=21000 d=1000 trials=48 threads=3 seed=72 iters=600 giveup=100 kdist=$KG ratio=$R ge=1 >> $D/runs/g1.jsonl
done
echo G1_DONE
