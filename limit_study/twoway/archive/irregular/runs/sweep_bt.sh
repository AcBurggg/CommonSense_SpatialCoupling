#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# (b) bt decoder re-tune at k=4 (regular), symmetric full scale, tuning seed 1 -> results.jsonl (tag s1_bt_*)
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
run() { tag=$1; shift; $R $tag sim $SYM $BEST "$@"; }
case "$1" in
a)
  r=${2:-6.0}
  for m in 2.0 2.5 3.5 4.5; do run s1_bt_m${m}_r$r ratio=$r bt_margin=$m; done
  for m in 1.5 5.0; do run s1_bt_mf${m}_r$r ratio=$r bt_margin_first=$m; done
  for f in 0.1 0.5; do run s1_bt_fp${f}_r$r ratio=$r float_prior=$f; done
  ;;
b)
  r=${2:-6.0}
  shift 2
  run s1_bt_custom_r${r}_$(echo "$@" | tr ' =' '_-') ratio=$r "$@"
  ;;
esac
echo SWEEPDONE bt $1
