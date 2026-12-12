#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# how much freedom is left when every column is unknown (no BP at all): free columns and inactivated columns
# per run, for several cost ratios.   kd1.sh <n> <ones> <seed> "<ratios>" [trials]
D=$STUDY/oneway/irr
source $D/runs/bin.sh
N=$1; DD=$2; SEED=$3; XS=$4; TR=${5:-12}
KD=$(python3 $D/pick_mix.py $N $DD interp)
for X in $XS; do
  R=$(python3 -c "import sys; sys.path.insert(0, '$D'); import pick_mix; print('%.4f' % ($X * pick_mix.limit_bits($N, $DD)))")
  L=$(python3 -c "print(round($R * $DD))")
  echo "n=$N ones=$DD x=$X rows=$L rows-n=$((L - N)):"
  $OSIM n=$N d=$DD trials=$TR threads=3 seed=$SEED iters=1 giveup=1 kdist=$KD ratio=$R ef=3 verbose=1 2>&1 | grep -a "ef A w<=[0-9]* T=0:" | grep -a -v "w<=0 " | sed 's/.*core \([0-9]*\) columns x \([0-9]*\) rows, inactivated \([0-9]*\), \([a-z]*\), free \(-*[0-9]*\), candidates \([0-9]*\) -> \(.*\)/   core \1x\2 inact \3 \4 free \5 -> \7/' | sort | uniq -c | sort -k8n | awk '{printf "%s  ", $0} END {print ""}' | cut -c1-900
done
