#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# tune.sh <sym|asym> <tag> [extra args...]  -- seed 1 only, 8 trials, appends to explore.jsonl
D=$STUDY/twoway/archive/later
case=$1; tag=$2; shift 2
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
SEED=${SEED:-1}; TR=${TR:-8}
if [ $case = sym ]; then C="n=100000 dA=1000 dB=1000 k=5 trials=$TR threads=4 seed=$SEED matrix=uniform ratio=${RATIO:-5.0}"
else C="n=100000 dA=200 dB=2000 k=5 trials=$TR threads=4 seed=$SEED matrix=uniform ratio=${RATIO:-4.5} max_rounds=40"; fi
OUT=${OUT:-$D/runs/explore.jsonl} bash $D/runs/run.sh $tag later $C $STK trace=1 "$@" | python3 $D/show.py - | head -1
