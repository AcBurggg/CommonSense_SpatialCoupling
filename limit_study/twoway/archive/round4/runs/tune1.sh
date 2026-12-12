#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1 tuning of the stacked operating point (24 trials per cell)
source $STUDY/twoway/archive/round4/runs/env.sh
F=tune1.jsonl
BT="bt_warm=0 float_prior=0.5"
SY="n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0 seed=1 trials=24"
AS="n=100000 dA=200 dB=2000 max_rounds=40 $FM seed=1 trials=24"
MIX="kdist=4:0.5,5:0.5"
case "$1" in
sym)
  run $F sym_bt_r6.0 sim $SY $BT ratio=6.0
  run $F sym_bt_r6.25 sim $SY $BT ratio=6.25
  run $F sym_bt_r6.125 sim $SY $BT ratio=6.125
  run $F sym_bt_r5.875 sim $SY $BT ratio=5.875
  run $F sym_bt_r6.25_fast sim $SY $BT ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05
  ;;
asym)
  run $F asy_r5.25_a85 sim $AS bt_warm=1 ratio=5.25 sw_alpha2=0.85
  run $F asy_bt_r5.25_a85 sim $AS $BT ratio=5.25 sw_alpha2=0.85
  run $F asy_bt_r5.125_a85 sim $AS $BT ratio=5.125 sw_alpha2=0.85
  run $F asy_bt_mix_r4.5_a85 sim $AS $BT $MIX ratio=4.5 sw_alpha2=0.85
  run $F asy_mix_r4.5_a80 sim $AS bt_warm=1 $MIX ratio=4.5 sw_alpha2=0.8
  run $F asy_bt_mix_r4.25_a85 sim $AS $BT $MIX ratio=4.25 sw_alpha2=0.85
  run $F asy_bt_mix_r4.0_a85 sim $AS $BT $MIX ratio=4.0 sw_alpha2=0.85
  run $F asy_bt_r4.5_a85 sim $AS $BT ratio=4.5 sw_alpha2=0.85
  ;;
esac
# honest-accounting tuning of the stacked points (seed 1, 16 trials)
if [ "$1" = honest ]; then
  SH="n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0 seed=1 trials=16"
  AH="n=100000 dA=200 dB=2000 max_rounds=40 $FM seed=1 trials=16"
  run $F h_sym_bt_r6.0 sim $SH $BT ratio=6.0 $HSYM
  run $F h_sym_bt_r6.0_m110 sim $SH $BT ratio=6.0 $HSYM est_margin=1.10
  run $F h_asy_r5.25_a85 sim $AH bt_warm=1 ratio=5.25 sw_alpha2=0.85 $HASY
  run $F h_asy_r5.25_a85_m1075 sim $AH bt_warm=1 ratio=5.25 sw_alpha2=0.85 $HASY est_margin=1.075
  run $F h_asy_mix_r4.5_m100 sim $AH $BT $MIX ratio=4.5 sw_alpha2=0.85 $HASY est_margin=1.0 abort_ratio=3.75
  run $F h_asy_mix_r4.25_m100 sim $AH $BT $MIX ratio=4.25 sw_alpha2=0.85 $HASY est_margin=1.0 abort_ratio=3.6
fi
