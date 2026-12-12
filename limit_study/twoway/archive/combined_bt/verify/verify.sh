#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Adversarial verification reruns on fresh seeds. Builds into /tmp/cs/vfy_* (own dirs), appends JSON to verify/results.jsonl
D=$STUDY/twoway/archive
V=$D/combined_bt/verify
OUT=$V/results.jsonl
LOG=$V/verify.log
B="g++ -O3 -march=native -std=c++17"
build() {
  mkdir -p /tmp/cs/vfy_cbt /tmp/cs/vfy_comb
  [ -x /tmp/cs/vfy_cbt/sim ] || $B -o /tmp/cs/vfy_cbt/sim $D/combined_bt/sim.cpp -lpthread || { echo "BUILD FAIL cbt" >> $LOG; exit 1; }
  [ -x /tmp/cs/vfy_comb/sim ] || $B -o /tmp/cs/vfy_comb/sim $D/combined/sim.cpp -lpthread || { echo "BUILD FAIL comb" >> $LOG; exit 1; }
}
rm -f /tmp/cs/vfy_cbt/sim /tmp/cs/vfy_comb/sim
build
echo "built $(date)" >> $LOG
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { # tag bin args...
  tag=$1; bin=$2; shift 2
  build
  t0=$(date +%s)
  out=$(/tmp/cs/$bin/sim "$@")
  t1=$(date +%s)
  if [ -z "$out" ]; then echo "EMPTY OUTPUT $tag $*" >> $LOG; return; fi
  line=$(echo "$out" | tail -n 1 | sed "s/^{/{\"vtag\":\"$tag\",\"vbin\":\"$bin\",\"vargs\":\"$*\",\"wall_s\":$((t1-t0)),/")
  echo "$line" >> $OUT
  echo "$tag $bin done in $((t1-t0))s" >> $LOG
}
for seed in 31337 2718 555; do
  S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=6 seed=$seed matrix=uniform"
  A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=6 seed=$seed matrix=uniform max_rounds=40"
  r sym_cbt_best   vfy_cbt  $S ratio=5.0 $STK $BTW
  r asym_cbt_best  vfy_cbt  $A ratio=4.5 $STK $BTW
  r sym_combined   vfy_comb $S ratio=7.5 $STK decoder=jd
  r asym_combined  vfy_comb $A ratio=5.0 $STK decoder=jd
  r sym_bp_base    vfy_comb $S ratio=7.0 decoder=bp
done
# extra: conservative 5.5 and cliff probe 4.75 on the fresh seeds (lower priority)
for seed in 31337 2718 555; do
  S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=6 seed=$seed matrix=uniform"
  r sym_cbt_5.5   vfy_cbt  $S ratio=5.5 $STK $BTW
  r sym_cbt_4.75  vfy_cbt  $S ratio=4.75 $STK $BTW
done
echo "ALL DONE $(date)" >> $LOG
