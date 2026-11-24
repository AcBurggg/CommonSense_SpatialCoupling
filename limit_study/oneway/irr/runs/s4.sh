#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale (d = 1000) with the Gaussian-elimination finish; seed 61 = the trials of s2/s3.
# usage: s4.sh "<ratios>" [seed] [outfile] [mixes: DE|BDE]
D=$STUDY/oneway/irr
mkdir -p /tmp/cs/irr
g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim4 $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
KDB="2:0.203,3:0.127,5:0.493,6:0.002,12:0.005,20:0.080,30:0.090"
KDD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
KDE="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
MIX="$KDD $KDE"
if [ "${4:-DE}" = "BDE" ]; then MIX="$KDB $KDD $KDE"; fi
for R in $1; do
  for KD in $MIX; do
    /tmp/cs/irr/osim4 n=101000 d=1000 trials=48 threads=${THREADS:-3} seed=${2:-61} iters=600 giveup=100 kdist=$KD ratio=$R ge=1 >> $D/runs/${3:-s4.jsonl}
  done
done
echo S4_DONE
