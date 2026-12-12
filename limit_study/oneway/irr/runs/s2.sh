#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale (d = 1000, n = 101000), 48 trials, fresh seed 61: LP mixes D and E, with finish + codeword repair
D=$STUDY/oneway/irr
# the binary is built here when it is missing (/tmp is wiped when WSL shuts down)
[ -x /tmp/cs/irr/osim2 ] || { mkdir -p /tmp/cs/irr; g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim2 $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }; }
KDD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
KDE="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
KDB="2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090"
for R in 9.5 9.25 9.0; do
  for KD in $KDB $KDD $KDE; do
    /tmp/cs/irr/osim2 n=101000 d=1000 trials=48 threads=2 seed=61 iters=600 giveup=100 kdist=$KD ratio=$R >> $D/runs/s2.jsonl
  done
done
echo S2_DONE
