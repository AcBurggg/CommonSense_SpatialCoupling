#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# fewer-rounds variant: SW plane-1 margin 1.12 (chosen on seed 1 with sw_only=1, sw_tune.jsonl)
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/results.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.12 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
for seed in 7 13 424242; do
  bash $D/runs/run.sh sym_btp_sw112  combined_bt n=100000 dA=1000 dB=1000 k=5 trials=8 threads=6 seed=$seed matrix=uniform ratio=5.0 $STK $BTW trace=1 > /dev/null
  bash $D/runs/run.sh asym_btp_sw112 combined_bt n=100000 dA=200 dB=2000 k=5 trials=8 threads=6 seed=$seed matrix=uniform max_rounds=40 ratio=4.5 $STK $BTW trace=1 > /dev/null
done
echo done
