#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Robustness: cliff check at lower ratios (fresh seeds) + fresh-seed small-scale stress.
TW=$STUDY/twoway/archive
V=$TW/r1sw/verify
OUT=$V/robust.jsonl
LOG=$V/robust.log
B=/tmp/cs/r1sw_verify
build() { [ -x $B/$1 ] || { mkdir -p $B; g++ -O3 -march=native -std=c++17 -o $B/$1 $2 -lpthread; } || { echo "BUILD FAIL $1" >> $LOG; exit 1; }; }
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { tag=$1; bin=$2; shift 2
  build new $TW/r1sw/sim.cpp; build ref $TW/combined_bt/sim.cpp
  out=$($B/$bin "$@" | tr -d '\0\r' | grep '^{')
  line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
  echo "$line" >> $OUT; echo "$tag $(date +%T)" >> $LOG; }
for seed in 31337 2718; do
  for ra in 4.75 4.5; do
    S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=$ra"
    r sym${ra}_ref ref $S $STK
    r sym${ra}_new new $S $STK r1clip=1
  done
done
for seed in 99 100; do
  S="n=20000 dA=200 dB=200 k=5 trials=64 threads=4 seed=$seed matrix=uniform ratio=5.0"
  r small_ref ref $S $STK
  r small_new new $S $STK r1clip=1
done
echo "ALL DONE $(date)" >> $LOG
