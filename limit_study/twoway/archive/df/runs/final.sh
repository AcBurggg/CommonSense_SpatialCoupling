#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# fresh-seed confirmation (seeds 777, 4242; never used for tuning) + small-scale stress gate
D=$STUDY/twoway/archive/df
source $D/runs/env.sh
build
SYMDF="n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1 sw_alpha0=1.10 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1"
ASYMDF="$ASYM sw_alpha=1.15 df=1 df_bpw=1 df_k2=4 df_r2=9 df_sw_alpha=1.3 df_sw_alpha2=1.3"
for S in 777 4242; do
  run fin_sym_df_s$S $D/runs/final.jsonl $SYMDF trials=8 threads=3 seed=$S
  run fin_asym_df_s$S $D/runs/final.jsonl $ASYMDF trials=8 threads=3 seed=$S
done
for S in 777 4242; do
  run fin_hsym_df_s$S $D/runs/final.jsonl $SYMDF $HSYM trials=8 threads=3 seed=$S
  run fin_hasym_df_s$S $D/runs/final.jsonl $ASYMDF $HASYM trials=8 threads=3 seed=$S
done
SMALL="n=20000 dA=200 dB=200 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1 sw_alpha0=1.10 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1"
for S in 5 6; do run stress_sym_df_s$S $D/runs/stress.jsonl $SMALL trials=64 threads=3 seed=$S; done
echo FINAL_DONE
