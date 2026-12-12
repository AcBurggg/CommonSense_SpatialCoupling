#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# round 2 chain 4: repro gate, asym finals (fresh seeds) + honest, hybrid with sa_float (dev), sym NACK-free rates (dev)
source $STUDY/twoway/archive/df/runs/env.sh
build
bash $D/runs/check_repro.sh
A2="$ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40"
for S in 2024 8675; do run r2fin_asym_s$S $D/runs/r2final.jsonl $A2 trials=8 threads=3 seed=$S; done
for S in 2024 8675; do run r2fin_hasym_s$S $D/runs/r2final.jsonl $A2 $HASYM trials=8 threads=3 seed=$S; done
for S in 3 7; do run hyb2_sym_s$S $D/runs/hyb.jsonl $SYM hyb=2 trials=6 threads=3 seed=$S; done
for S in 7 13; do
  run r2s3_sym_a0114_s$S $D/runs/r2sweep3.jsonl $SYMDF df_sfold=1 sw_alpha0=1.14 trials=8 threads=3 seed=$S
  run r2s3_sym_d118_s$S $D/runs/r2sweep3.jsonl $SYMDF df_sfold=1 df_sw_alpha=1.18 df_sw_alpha2=1.15 trials=8 threads=3 seed=$S
done
echo R2C4_DONE
