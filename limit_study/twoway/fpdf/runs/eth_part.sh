#!/bin/bash
# one part of a real-key run (called by eth_real.sh):
#   eth_part.sh <part_NNN.bin> <outdir> <eta0> <omp> <alice estimate of a> <alice estimate of b> [extra key=value ...]
# Skips a part whose result exists, so an interrupted run can be resumed by starting eth_real.sh again.
F=$1; OUT=$2; E=$3; OMP=$4; EA=$5; EB=$6; shift 6
B=$(basename $F .bin)
[ -s $OUT/$B.json ] && exit 0
NUM=$((10#${B#part_}))
EH="3:0.4101,6:0.1505,8:0.2203,16:0.0484,20:0.1046,50:0.0613,100:0.0047"
/tmp/cs/fpdf/fpdf keys=$F trials=1 threads=1 omp=$OMP c=8 eta0=$E kd0=$EH damp=0.5 topup_max=3 iters=300 \
  seed=$((5000 + NUM)) est_a_abs=$EA est_b_abs=$EB verbose=1 "$@" > $OUT/$B.json.tmp 2> $OUT/$B.err \
  && mv -f $OUT/$B.json.tmp $OUT/$B.json
echo "$B $(grep -o '"ok":[0-9]*,' $OUT/$B.json 2>/dev/null) $(grep -o '"avg_KB":[0-9.]*' $OUT/$B.json 2>/dev/null) $(grep -o '"avg_msgs":[0-9.]*' $OUT/$B.json 2>/dev/null)"
