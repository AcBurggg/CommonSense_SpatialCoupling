#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# round 2 chain 3: asym r2=7 uncapped (dev), hybrid dev, symmetric finals on fresh seeds + honest + stress
source $STUDY/twoway/archive/df/runs/env.sh
build
for S in 7 13; do
  run hgf3_asym_r7_cap40_s$S $D/runs/hgf.jsonl $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40 trials=8 threads=3 seed=$S
  run hgf3_asym_r7_cap40_fresh_s$S $D/runs/hgf.jsonl $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_fresh=2 df_max_msgs=40 trials=8 threads=3 seed=$S
done
for S in 3 7; do run hyb1_sym_s$S $D/runs/hyb.jsonl $SYM hyb=1 trials=6 threads=3 seed=$S; done
for S in 2024 8675; do
  run r2fin_sym_sfold_s$S $D/runs/r2final.jsonl $SYMDF df_sfold=1 trials=8 threads=3 seed=$S
done
for S in 2024 8675; do
  run r2fin_hsym_sfold_s$S $D/runs/r2final.jsonl $SYMDF df_sfold=1 $HSYM trials=8 threads=3 seed=$S
done
SMALL="n=20000 dA=200 dB=200 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1 sw_alpha0=1.10 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1 df_sfold=1"
for S in 11 12; do run r2stress_sym_sfold_s$S $D/runs/r2stress.jsonl $SMALL trials=64 threads=3 seed=$S; done
echo R2C3_DONE
