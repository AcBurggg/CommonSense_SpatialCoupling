#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Row-irregular graph (rowsplit=f:a), symmetric, seed 1 -> results.jsonl; binary sim_rs (= sim.cpp with rowsplit; built by hand at the time, no script builds it)
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
SM="n=20000 dA=200 dB=200 trials=8 threads=4 seed=1"
run() { tag=$1; shift; $R $tag sim_rs $SYM $BEST "$@"; }
case "$1" in
smoke)
  bash $D/runs/run.sh repro.jsonl small_sym_best_simrs sim_rs $SM $BEST ratio=6.0
  python3 $D/cmp.py $D/runs/repro.jsonl small_sym_best_r3 $D/runs/repro.jsonl small_sym_best_simrs
  bash $D/runs/run.sh results.jsonl sm_rs_1_0.5_r6.0 sim_rs $SM $BEST ratio=6.0 rowsplit=0.5:1
  ;;
a)
  run s1_rs1f0.5_r6.0 ratio=6.0 rowsplit=0.5:1
  run s1_rs1f0.4_r6.0 ratio=6.0 rowsplit=0.4:1
  run s1_rs2f0.3_r6.0 ratio=6.0 rowsplit=0.3:2
  run s1_rs1f0.6_r6.0 ratio=6.0 rowsplit=0.6:1
  run s1_rs1f0.5_r6.5 ratio=6.5 rowsplit=0.5:1
  ;;
esac
echo SWEEPDONE rs $1
