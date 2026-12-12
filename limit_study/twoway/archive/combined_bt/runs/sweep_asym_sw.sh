#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/sweep.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1"
BT="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=${TH:-6} seed=1 matrix=uniform max_rounds=40"
for x in "$@"; do set -- $x; bash $D/runs/run.sh sw_asym_btw_sw combined_bt $A ratio=$1 $STK sw_alpha=$2 sw_alpha2=$3 sw_inc=0.03 $BT trace=1 > /dev/null; echo "asym $x"; done
echo done
