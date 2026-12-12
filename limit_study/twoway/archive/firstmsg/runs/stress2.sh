#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/firstmsg
export OUT=$D/runs/stress.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
N4="sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_alpha2=1.3 sw_dv2=4 sw_f2b=0.2 sw_fhb=0"
for s in 5 6; do
  bash $D/runs/run.sh stress_k4_r5.5_n4_mr20 firstmsg n=20000 dA=200 dB=200 k=4 trials=64 threads=1 seed=$s matrix=uniform ratio=5.5 max_rounds=20 $STK $N4 > /dev/null
done
bash $D/runs/run.sh stress_k4_r6.0_n4_mr20 firstmsg n=20000 dA=200 dB=200 k=4 trials=64 threads=1 seed=5 matrix=uniform ratio=6.0 max_rounds=20 $STK $N4 > /dev/null
python3 $D/summ.py $D/runs/stress.jsonl
