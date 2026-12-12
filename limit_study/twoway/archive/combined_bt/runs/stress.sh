#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small-scale stress: n=20000 dA=dB=200, 64 trials per row -> stress.jsonl. usage: stress.sh <ratio> [seed]
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/stress.jsonl
R=$1; seed=${2:-5}
S="n=20000 dA=200 dB=200 k=5 trials=64 threads=6 seed=$seed matrix=uniform"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
bash $D/runs/run.sh stress_btp        combined_bt $S ratio=$R $STK decoder=bt bt_mode=2 sa_float=1 bt_warm=1 > /dev/null


echo "stress $R $seed done"
