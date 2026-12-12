#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# round 2 chain 5: symmetric NACK-free plane-0 rate (sw_alpha0=1.14) finals on fresh seeds + honest + stress
source $STUDY/twoway/archive/df/runs/env.sh
build
S5="$SYMDF df_sfold=1 sw_alpha0=1.14"
for S in 2024 8675 5150; do run r2fin_sym_a0114_s$S $D/runs/r2final.jsonl $S5 trials=8 threads=3 seed=$S; done
for S in 2024 8675; do run r2fin_hsym_a0114_s$S $D/runs/r2final.jsonl $S5 $HSYM trials=8 threads=3 seed=$S; done
SMALL="n=20000 dA=200 dB=200 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1 sw_alpha0=1.14 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1 df_sfold=1"
for S in 11 12; do run r2stress_sym_a0114_s$S $D/runs/r2stress.jsonl $SMALL trials=64 threads=3 seed=$S; done
A2="n=20000 dA=40 dB=400 max_rounds=40 k=4 $FM kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.15 sw_alpha2=0.9 df=1 df_bpw=1 df_k2=4 df_r2=7 df_sw_alpha=1.3 df_sw_alpha2=1.3 df_sfold=1 df_hgf=1 df_max_msgs=40"
for S in 11 12; do run r2stress_asym_s$S $D/runs/r2stress.jsonl $A2 trials=64 threads=3 seed=$S; done
echo R2C5_DONE
