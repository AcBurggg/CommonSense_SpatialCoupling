#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Near-regular mixes around k=4 (local optimum check), symmetric full scale, seed 1 -> results.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
run() { tag=$1; shift; $R $tag sim $SYM $BEST "$@"; }
for r in 5.75 6.0; do run s1_m4c5_r$r kdist=4:0.9,5:0.1 ratio=$r; done
run s1_m4c3_r6.0 kdist=3:0.05,4:0.95 ratio=6.0
run s1_m4c12_r6.0 kdist=4:0.95,12:0.05 ratio=6.0
run s1_m4c12_r5.75 kdist=4:0.95,12:0.05 ratio=5.75
run s1_reg4_r5.75 ratio=5.75
run s1_reg4_r6.25 ratio=6.25
echo SWEEPDONE 2
