#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# ratio sweep with bt_warm=1 + sa_float=1 on the tuning seed (seed=1), trials=8 -> sweep.jsonl
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/sweep.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1"
SWB="sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BT="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=6 seed=1 matrix=uniform"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=6 seed=1 matrix=uniform max_rounds=40"
if [ "$1" = sym ]; then
  for r in 5.0 5.5 4.5 6.0 6.5 7.5; do bash $D/runs/run.sh sw_sym_btw combined_bt $S ratio=$r $STK $SWB $BT trace=1 > /dev/null; echo "sym $r"; done
else
  for r in 4.0 3.5 3.0 4.5 5.0; do bash $D/runs/run.sh sw_asym_btw combined_bt $A ratio=$r $STK $SWB $BT trace=1 > /dev/null; echo "asym $r"; done
fi
echo "warm $1 done"
