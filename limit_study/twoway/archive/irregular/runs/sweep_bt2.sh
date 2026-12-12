#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# (b) bt decoder re-tune at k=4, round 2: wider margins, warm start, sa_float, BP damping; seed 1 -> results.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=1"
run() { tag=$1; shift; $R $tag sim $SYM $BEST "$@"; }
run s1_bt_m0.5_r6.0 ratio=6.0 bt_margin=0.5
run s1_bt_m8_r6.0 ratio=6.0 bt_margin=8
run s1_bt_m15_r6.0 ratio=6.0 bt_margin=15
run s1_bt_warm0_r6.0 ratio=6.0 bt_warm=0
run s1_bt_saf0_r6.0 ratio=6.0 sa_float=0
run s1_bt_damp0.3_r6.0 ratio=6.0 bp_damp=0.3
run s1_bt_damp0.7_r6.0 ratio=6.0 bp_damp=0.7
run s1_bt_m8_r5.5 ratio=5.5 bt_margin=8
run s1_bt_m1_r5.5 ratio=5.5 bt_margin=1
run s1_bt_fp0.1_r5.5 ratio=5.5 float_prior=0.1
run s1_bt_mf8_r5.5 ratio=5.5 bt_margin_first=8
echo SWEEPDONE bt2
