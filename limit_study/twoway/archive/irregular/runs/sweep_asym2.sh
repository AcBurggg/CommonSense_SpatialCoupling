#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# asymmetric threshold probes for the mixes, seed 1 -> results.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh results.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
ASY="n=100000 dA=200 dB=2000 trials=8 threads=4 seed=1 max_rounds=40"
runa() { tag=$1; shift; $R $tag sim $ASY $BEST sw_alpha2=0.8 "$@"; }
runa s1a_reg4_r4.5 ratio=4.5
runa s1a_reg4_r4.25 ratio=4.25
runa s1a_m45_r4.5 ratio=4.5 kdist=4:0.5,5:0.5
runa s1a_m45_r4.0 ratio=4.0 kdist=4:0.5,5:0.5
runa s1a_m46_r4.5 ratio=4.5 kdist=4:0.8,6:0.2
runa s1a_m4c5_r5.0 ratio=5.0 kdist=4:0.9,5:0.1
runa s1a_m4c5_r4.5 ratio=4.5 kdist=4:0.9,5:0.1
runa s1a_m48_r4.5 ratio=4.5 kdist=4:0.85,8:0.15
runa s1a_m45_r4.75 ratio=4.75 kdist=4:0.5,5:0.5
echo SWEEPDONE asym2
