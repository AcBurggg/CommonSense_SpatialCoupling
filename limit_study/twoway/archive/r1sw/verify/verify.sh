#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Adversarial verifier reruns: fresh build of both binaries, new seeds.
TW=$STUDY/twoway/archive
V=$TW/r1sw/verify
OUT=$V/results.jsonl
LOG=$V/verify.log
B=/tmp/cs/r1sw_verify
mkdir -p $B
build() { [ -x $B/$1 ] || g++ -O3 -march=native -std=c++17 -o $B/$1 $2 -lpthread || { echo "BUILD FAIL $1" >> $LOG; exit 1; }; }
rm -f $B/new $B/ref
build new $TW/r1sw/sim.cpp
build ref $TW/combined_bt/sim.cpp
echo "built $(date)" >> $LOG
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { tag=$1; bin=$2; shift 2
  build new $TW/r1sw/sim.cpp; build ref $TW/combined_bt/sim.cpp
  out=$($B/$bin "$@" | tr -d '\0\r' | grep '^{')
  line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
  echo "$line" >> $OUT; echo "$tag $(date +%T)" >> $LOG; }
for seed in 31337 2718 555; do
  S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=5.0"
  A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=$seed matrix=uniform ratio=4.5 max_rounds=40"
  r sym_ref   ref $S $STK trace=1
  r sym_new   new $S $STK trace=1 r1clip=1
  r asym_ref  ref $A $STK trace=1
  r asym_new  new $A $STK trace=1 r1clip=1
  r sym_repro new $S $STK trace=1
  [ $seed = 31337 ] && r asym_repro new $A $STK trace=1
done
echo "ALL DONE $(date)" >> $LOG
