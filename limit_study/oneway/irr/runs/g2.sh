#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# n/d = 21, closer to the threshold (6.27 = 1.081x) and a second seed for the small scale
D=$STUDY/oneway/irr
# same binary as g1.sh; built here when it is missing (/tmp is wiped when WSL shuts down)
[ -x /tmp/cs/irr/osim4 ] || { mkdir -p /tmp/cs/irr; g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim4 $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }; }
KG="2:0.3428,3:0.2505,5:0.1609,6:0.0706,8:0.0672,12:0.0143,16:0.0185,20:0.0481,30:0.0171,50:0.0098,100:0.0003"
for R in 6.36 6.33 6.30; do
  /tmp/cs/irr/osim4 n=210000 d=10000 trials=24 threads=2 seed=73 iters=1200 giveup=200 kdist=$KG ratio=$R ge=1 topup=0.01 >> $D/runs/g2.jsonl
done
for R in 6.8 6.7 6.6 6.5; do
  /tmp/cs/irr/osim4 n=21000 d=1000 trials=96 threads=2 seed=74 iters=600 giveup=100 kdist=$KG ratio=$R ge=1 >> $D/runs/g2.jsonl
done
echo G2_DONE
