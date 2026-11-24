#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final runs: seeds 7 13 424242, trials=8 -> results.jsonl (one line per tag/seed)
D=$STUDY/twoway/archive/later
bash $D/runs/build.sh check >/dev/null
export OUT=$D/runs/results.jsonl
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
STK112=${STK/sw_alpha=1.08/sw_alpha=1.12}
for seed in ${SEEDS:-7 13 424242}; do
  S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=5.0"
  A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=4.5 max_rounds=40"
  r() { bash $D/runs/run.sh "$@" > /dev/null; }
  r sym_cbt_off      later $S $STK trace=1
  r sym_pool         later $S $STK trace=1 later_pool=1
  r sym_pool_pq2     later $S $STK trace=1 later_pool=1 later_pq=2 later_end=1
  r sym_pool_pq2_sw112 later $S $STK112 trace=1 later_pool=1 later_pq=2 later_end=1
  r sym_cbt_sw112    later $S $STK112 trace=1
  r asym_cbt_off     later $A $STK trace=1
  r asym_pool        later $A $STK trace=1 later_pool=1
  r asym_pool_pq2    later $A $STK trace=1 later_pool=1 later_pq=2 later_end=1
  echo "seed $seed done"
done
echo done
