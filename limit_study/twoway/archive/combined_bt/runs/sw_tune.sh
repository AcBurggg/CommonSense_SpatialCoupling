#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# SW first-message margins at the higher load (sw_only=1: SW stage only), tuning seed 1
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/sw_tune.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa decoder=bt commit_llr=1 sw_only=1"
case=$1; r=$2; th=${3:-2}
if [ "$case" = sym ]; then S="n=100000 dA=1000 dB=1000 k=5 trials=24 threads=$th seed=1 matrix=uniform"; else S="n=100000 dA=200 dB=2000 k=5 trials=24 threads=$th seed=1 matrix=uniform"; fi
for a in "1.08 1.5 0.03" "1.04 1.4 0.03" "1.04 1.3 0.03" "1.06 1.5 0.02" "1.12 1.5 0.03" "1.08 1.8 0.03" "1.02 1.3 0.02"; do
  set -- $a
  bash $D/runs/run.sh swt_$case combined_bt $S ratio=$r $STK sw_alpha=$1 sw_alpha2=$2 sw_inc=$3 | python3 -I -c "import json,sys; d=json.loads(sys.stdin.read()); print('$case $r', '$a', 'ok', d['success'], 'first_all', d['avg_first_all_KB'], 'inc', d['avg_sw_increments'], 'p1', d['sw_inc_plane1'], 'p2', d['sw_inc_plane2'], 'swfail', d['sw_fail'])"
done
