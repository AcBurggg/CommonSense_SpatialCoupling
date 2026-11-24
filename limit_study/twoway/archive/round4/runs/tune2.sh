#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1 follow-up: the bt re-tune (bt_warm=0) breaks the kdist asym point below 4.5 -> re-check with bt_warm=1,
# and SW margins for the mix (its load per counter is higher, so the k=4-tuned SW code NACKs ~5 times)
source $STUDY/twoway/archive/round4/runs/env.sh
F=tune1.jsonl
AS="n=100000 dA=200 dB=2000 max_rounds=40 $FM seed=1 trials=24"
AH="n=100000 dA=200 dB=2000 max_rounds=40 $FM seed=1 trials=16"
MIX="kdist=4:0.5,5:0.5"
W1="bt_warm=1 float_prior=0.5"
case "$1" in
a)
  run $F asy_w1_mix_r4.25_a80 sim $AS bt_warm=1 $MIX ratio=4.25 sw_alpha2=0.8
  run $F asy_w1fp_mix_r4.5_a80 sim $AS $W1 $MIX ratio=4.5 sw_alpha2=0.8
  run $F asy_mix_r4.5_sw109_a90 sim $AS bt_warm=1 $MIX ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9
  ;;
h)
  run $F h_asy_w1_mix_r4.5_m100 sim $AH bt_warm=1 $MIX ratio=4.5 sw_alpha2=0.8 $HASY est_margin=1.0 abort_ratio=3.75
  run $F h_asy_w1_mix_r4.5_m1025 sim $AH bt_warm=1 $MIX ratio=4.5 sw_alpha2=0.8 $HASY
  ;;
esac
