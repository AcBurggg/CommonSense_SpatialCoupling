#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Round-3 stacking smoke test, tuning seed 1 only. Merged = firstmsg + r1sw + later (textual 3-way merge on combined_bt).
T=$STUDY/twoway/archive
B=/tmp/cs/round3
mkdir -p $B
OUT=$T/round3/runs/smoke.jsonl
[ -x $B/sim ] || g++ -O3 -march=native -std=c++17 -o $B/sim $T/round3/sim.cpp -lpthread
[ -x $B/cbt ] || g++ -O3 -march=native -std=c++17 -o $B/cbt $T/combined_bt/sim.cpp -lpthread
[ -x $B/fm ] || g++ -O3 -march=native -std=c++17 -o $B/fm $T/firstmsg/sim.cpp -lpthread
CBT="k=5 matrix=uniform ratio=5.0 ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
ASY="n=100000 dA=200 dB=2000 trials=8 threads=4 seed=1 max_rounds=40"
run() { tag=$1; bin=$2; shift 2; r=$($B/$bin "$@" 2>/dev/null | tail -1); echo "{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $OUT; echo "$tag done"; }
case "$1" in
repro)
 run sym_cbt_ref cbt $SYM $CBT
 run sym_cbt_merged sim $SYM $CBT
 run sym_fm_ref fm $SYM $FM ratio=6.0 sw_alpha2=1.0
 run sym_fm_merged sim $SYM $FM ratio=6.0 sw_alpha2=1.0 ;;
combo)
 run sym_fm_clip sim $SYM $FM ratio=6.0 sw_alpha2=1.0 r1clip=1
 run sym_fm_clip_pool sim $SYM $FM ratio=6.0 sw_alpha2=1.0 r1clip=1 later_pool=1
 run asy_fm_ref fm $ASY $FM ratio=5.5 sw_alpha2=0.8
 run asy_fm_clip_pool sim $ASY $FM ratio=5.5 sw_alpha2=0.8 r1clip=1 later_pool=1 ;;
esac
