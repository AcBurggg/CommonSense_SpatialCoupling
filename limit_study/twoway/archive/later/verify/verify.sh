#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Adversarial verification of lever "later": fresh seeds 31337 2718 555, trials=8 threads=4.
set -e
SC=$STUDY/twoway/archive
V=$SC/later/verify
OUT=$V/results.jsonl
BD=/tmp/cs/later_verify
mkdir -p $BD
B="g++ -O3 -march=native -std=c++17"
$B -o $BD/later $SC/later/sim.cpp -lpthread
$B -o $BD/cbt $SC/combined_bt/sim.cpp -lpthread
echo built
set +e
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
STK112=${STK/sw_alpha=1.08/sw_alpha=1.12}
r() { tag=$1; bin=$2; shift 2
  [ -x $BD/$bin ] || { $B -o $BD/later $SC/later/sim.cpp -lpthread; $B -o $BD/cbt $SC/combined_bt/sim.cpp -lpthread; }
  out=$($BD/$bin "$@")
  line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
  echo "$line" >> $OUT
  echo "$tag $bin done"
}
for seed in ${SEEDS:-31337 2718 555}; do
  S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=5.0"
  A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=4.5 max_rounds=40"
  r sym_cbt          cbt   $S $STK trace=1
  r sym_later_off    later $S $STK trace=1
  r sym_pool         later $S $STK trace=1 later_pool=1
  r sym_pool_pq2_end later $S $STK trace=1 later_pool=1 later_pq=2 later_end=1
  r sym_pool_pq2_sw112 later $S $STK112 trace=1 later_pool=1 later_pq=2 later_end=1
  r sym_cbt_sw112    cbt   $S $STK112 trace=1
  r asym_cbt         cbt   $A $STK trace=1
  r asym_later_off   later $A $STK trace=1
  r asym_pool        later $A $STK trace=1 later_pool=1
  r asym_pool_pq2_end later $A $STK trace=1 later_pool=1 later_pq=2 later_end=1
  echo "seed $seed done"
done
echo ALLDONE
