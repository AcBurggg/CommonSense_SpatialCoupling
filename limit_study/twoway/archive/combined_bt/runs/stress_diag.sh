#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive/combined_bt
export OUT=$D/runs/stress.jsonl
S="n=20000 dA=200 dB=200 k=5 trials=64 threads=6 seed=5 matrix=uniform ratio=5.0"
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
/tmp/cs/combined_bt/sim $S $STK decoder=bt bt_mode=2 sa_float=1 bt_warm=1 verbose=1 2>&1 >/dev/null | grep "ok=0"
bash $D/runs/run.sh stress_bt_saf_nowarm combined_bt $S $STK decoder=bt bt_mode=2 sa_float=1 > /dev/null
bash $D/runs/run.sh stress_bt_warm_nofloat combined_bt $S $STK decoder=bt bt_mode=2 bt_warm=1 > /dev/null
bash $D/runs/run.sh stress_bt_mr20 combined_bt $S $STK decoder=bt bt_mode=2 sa_float=1 bt_warm=1 max_rounds=20 > /dev/null
