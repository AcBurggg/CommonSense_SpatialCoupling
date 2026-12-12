#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/sweep.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1"
SWB="sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=5 seed=1 matrix=uniform"
bash $D/runs/run.sh sw_sym_bt_saf combined_bt $S ratio=5.0 $STK $SWB decoder=bt bt_mode=2 sa_float=1 float_prior=0.1 trace=1 > /dev/null
bash $D/runs/run.sh sw_sym_bt_saf combined_bt $S ratio=5.0 $STK $SWB decoder=bt bt_mode=2 sa_float=1 float_prior=0.5 trace=1 > /dev/null
bash $D/runs/run.sh sw_sym_bt_saf combined_bt $S ratio=4.75 $STK $SWB decoder=bt bt_mode=2 sa_float=1 trace=1 > /dev/null
bash $D/runs/run.sh sw_sym_bt_saf combined_bt $S ratio=6.0 $STK $SWB decoder=bt bt_mode=2 sa_float=1 trace=1 > /dev/null
echo done
