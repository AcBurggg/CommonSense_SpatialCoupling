#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Round-3 stacked config (firstmsg k=4 + r1clip=1 + later_pool=1) vs combined_bt and firstmsg, from the merged binary.
T=$STUDY/twoway/archive
B=/tmp/cs/round3
mkdir -p $B
OUT=$T/round3/runs/final.jsonl
[ -x $B/sim ] || g++ -O3 -march=native -std=c++17 -o $B/sim $T/round3/sim.cpp -lpthread
CBT="k=5 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
CBTA="k=5 matrix=uniform ratio=4.5 ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
run() { tag=$1; seed=$2; shift 2; r=$($B/sim trials=8 threads=4 seed=$seed "$@" 2>/dev/null | tail -1); echo "{\"tag\":\"$tag\",\"seed\":$seed,\"args\":\"$*\",\"res\":$r}" >> $OUT; echo "$tag $seed done"; }
SYM="n=100000 dA=1000 dB=1000"
ASY="n=100000 dA=200 dB=2000 max_rounds=40"
for s in 7 13 424242 31337 2718 555; do
  run sym_combo $s $SYM $FM ratio=6.0 sw_alpha2=1.0 r1clip=1 later_pool=1
  run asy_combo $s $ASY $FM ratio=5.5 sw_alpha2=0.8 r1clip=1 later_pool=1
done
for s in 7 13 424242; do
  run sym_cbt $s $SYM $CBT
  run asy_cbt $s $ASY $CBTA
  run sym_fm $s $SYM $FM ratio=6.0 sw_alpha2=1.0
  run asy_fm $s $ASY $FM ratio=5.5 sw_alpha2=0.8
done
echo ALLDONE
