#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/archive
V=$D/combined_bt/verify
OUT=$V/robust.jsonl
B="g++ -O3 -march=native -std=c++17"
mkdir -p /tmp/cs/vfy_cbt
[ -x /tmp/cs/vfy_cbt/sim ] || $B -o /tmp/cs/vfy_cbt/sim $D/combined_bt/sim.cpp -lpthread
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03"
BTW="decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
r() { tag=$1; shift; out=$(/tmp/cs/vfy_cbt/sim "$@" | tail -n 1); echo "$out" | sed "s/^{/{\"vtag\":\"$tag\",\"vargs\":\"$*\",/" >> $OUT; echo "$tag done"; }
r sym5.0_48 n=100000 dA=1000 dB=1000 k=5 trials=48 threads=6 seed=9001 matrix=uniform ratio=5.0 $STK $BTW
r sym4.5_24 n=100000 dA=1000 dB=1000 k=5 trials=24 threads=6 seed=9002 matrix=uniform ratio=4.5 $STK $BTW
r asym4.5_48 n=100000 dA=200 dB=2000 k=5 trials=48 threads=6 seed=9003 matrix=uniform ratio=4.5 max_rounds=40 $STK $BTW
r small5.0_64 n=20000 dA=200 dB=200 k=5 trials=64 threads=6 seed=9004 matrix=uniform ratio=5.0 $STK $BTW
echo ROBUST DONE
