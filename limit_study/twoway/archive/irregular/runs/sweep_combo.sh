#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# (b) combinations of the single-knob bt wins at k=4, plus the asymmetric case; seed 1 -> results.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
ASY="n=100000 dA=200 dB=2000 trials=8 threads=4 seed=1 max_rounds=40"
run() { tag=$1; shift; $R $tag sim $SYM $BEST "$@"; }
runa() { tag=$1; shift; $R $tag sim $ASY $BEST sw_alpha2=0.8 "$@"; }
case "$1" in
sym)
  run s1_cb_w0fp5_r6.0 ratio=6.0 bt_warm=0 float_prior=0.5
  run s1_cb_w0fp5m8_r6.0 ratio=6.0 bt_warm=0 float_prior=0.5 bt_margin=8
  run s1_cb_w0_r6.25 ratio=6.25 bt_warm=0
  run s1_cb_w0fp5_r6.25 ratio=6.25 bt_warm=0 float_prior=0.5
  run s1_cb_w0_r5.75 ratio=5.75 bt_warm=0
  run s1_cb_w0_m4c5_r6.0 ratio=6.0 bt_warm=0 kdist=4:0.9,5:0.1
  ;;
asym)
  runa s1a_reg4_r5.5 ratio=5.5
  runa s1a_w0_r5.5 ratio=5.5 bt_warm=0
  runa s1a_fp5_r5.5 ratio=5.5 float_prior=0.5
  runa s1a_m8_r5.5 ratio=5.5 bt_margin=8
  runa s1a_m4c5_r5.5 ratio=5.5 kdist=4:0.9,5:0.1
  runa s1a_m45_r5.0 ratio=5.0 kdist=4:0.5,5:0.5
  runa s1a_reg4_r5.0 ratio=5.0
  runa s1a_m46_r5.0 ratio=5.0 kdist=4:0.8,6:0.2
  ;;
esac
echo SWEEPDONE combo $1
