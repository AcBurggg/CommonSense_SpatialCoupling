#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale (d = 1000), same seed 61 as s2 so the trials are identical: does guess-and-restart remove the
# near-miss failures of the LP mixes?
D=$STUDY/oneway/irr
g++ -O3 -march=native -ffast-math -std=c++17 -Wall -o /tmp/cs/irr/osim3 $D/osim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
KDD="2:0.2092,3:0.2360,5:0.2755,6:0.0587,8:0.0426,12:0.0332,16:0.0180,20:0.0529,30:0.0664,50:0.0068,100:0.0008"
KDE="2:0.2076,3:0.2746,5:0.2001,6:0.0787,8:0.0576,12:0.0431,16:0.0231,20:0.0518,30:0.0529,50:0.0092,100:0.0014"
for R in $1; do
  for KD in $KDD $KDE; do
    /tmp/cs/irr/osim3 n=101000 d=1000 trials=48 threads=2 seed=${2:-61} iters=600 giveup=100 kdist=$KD ratio=$R guess=24 >> $D/runs/${3:-s3.jsonl}
  done
done
echo S3_DONE
