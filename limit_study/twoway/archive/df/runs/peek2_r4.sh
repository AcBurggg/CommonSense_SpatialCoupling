#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# what does a bigger / lower-density first message buy in the existing round4 simulator?
cd $STUDY || exit 1
mkdir -p /tmp/cs/my_round4
[ -x /tmp/cs/my_round4/sim ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/my_round4/sim twoway/archive/round4/sim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
OUT=twoway/archive/df/runs/peek2_r4.jsonl; : > $OUT
FM="matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1 sw_alpha2=1.0 bt_warm=0 float_prior=0.5"
S="n=100000 dA=1000 dB=1000 trials=4 threads=4 seed=5"
for KR in "4 6.125" "4 7" "4 8" "4 9" "3 7" "3 8" "3 9" "3 10" "5 8"; do
  set -- $KR
  /tmp/cs/my_round4/sim $S $FM k=$1 ratio=$2 >> $OUT
done
echo DONE
