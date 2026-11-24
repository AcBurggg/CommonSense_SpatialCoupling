#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Coarse screen of degree mixes, symmetric full scale, tuning seed 1 -> results.jsonl (tag s1_*)
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
run() { tag=$1; shift; $R $tag sim $SYM $BEST "$@"; }
case "$1" in
a)
  for r in 5.0 5.5 6.0; do run s1_reg4_r$r ratio=$r; done
  for r in 5.5 6.0; do run s1_m35_r$r kdist=3:0.5,5:0.5 ratio=$r; done
  for r in 5.5 6.0; do run s1_m45_r$r kdist=4:0.5,5:0.5 ratio=$r; done
  for r in 5.5 6.0; do run s1_m48_r$r kdist=4:0.85,8:0.15 ratio=$r; done
  ;;
b)
  for r in 6.0 6.5; do run s1_m34_r$r kdist=3:0.2,4:0.8 ratio=$r; done
  run s1_m35_r6.5 kdist=3:0.5,5:0.5 ratio=6.5
  for r in 5.5 6.0; do run s1_m46_r$r kdist=4:0.8,6:0.2 ratio=$r; done
  for r in 6.0; do run s1_m346_r$r kdist=3:0.25,4:0.5,6:0.25 ratio=$r; done
  for r in 6.0 6.5; do run s1_m38_r$r kdist=3:0.8,8:0.2 ratio=$r; done
  ;;
esac
echo SWEEPDONE $1
