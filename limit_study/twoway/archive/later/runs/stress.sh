#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small-scale stress (n=20000, dA=dB=200, 64 trials): silent errors / detected failures -> stress.jsonl
D=$STUDY/twoway/archive/later
bash $D/runs/build.sh check >/dev/null
export OUT=$D/runs/stress.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
for seed in 5 6; do
  S="n=20000 dA=200 dB=200 k=5 trials=64 threads=4 seed=$seed matrix=uniform ratio=5.5"
  bash $D/runs/run.sh st_off later $S $STK > /dev/null
  bash $D/runs/run.sh st_pool_pq2 later $S $STK later_pool=1 later_pq=2 later_end=1 > /dev/null
  bash $D/runs/run.sh st_pq2_pqf1 later $S $STK later_pool=1 later_pq=3 later_end=1 later_pqf=1 > /dev/null
  echo "stress seed $seed done"
done
echo done
