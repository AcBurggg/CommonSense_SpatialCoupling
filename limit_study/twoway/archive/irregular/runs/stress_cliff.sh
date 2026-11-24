#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# asym margin check: small-scale stress one ratio step below the chosen 4.5 (2 x 64) -> stress.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh stress.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SMA="n=20000 dA=40 dB=400 trials=64 threads=4 max_rounds=40"
for s in 5 6; do
  $R st_reg_asym_r4.25 sim $SMA seed=$s $BEST ratio=4.25 sw_alpha2=0.8
  $R st_irr_asym_m45_r4.25 sim $SMA seed=$s $BEST ratio=4.25 sw_alpha2=0.8 kdist=4:0.5,5:0.5
  $R st_irr_asym_m4c5_r4.25 sim $SMA seed=$s $BEST ratio=4.25 sw_alpha2=0.8 kdist=4:0.9,5:0.1
done
