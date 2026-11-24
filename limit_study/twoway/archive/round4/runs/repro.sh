#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# flags-off reproduction: round4 vs round3 / irregular / honest binaries, seed 1, small and full scale
source $STUDY/twoway/archive/round4/runs/env.sh
F=repro.jsonl
S1="n=20000 dA=200 dB=200 $FM bt_warm=1 ratio=6.0 sw_alpha2=1.0 seed=1 trials=4 trace=1"
A1="n=20000 dA=40 dB=400 max_rounds=40 $FM bt_warm=1 ratio=5.5 sw_alpha2=0.8 seed=1 trials=4 trace=1"
for b in sim r3; do run $F s_r3sym $b $S1; run $F s_r3asy $b $A1; done
for b in sim r3; do run $F s_bt $b $S1 bt_warm=0 float_prior=0.5; done
for b in sim irr; do run $F s_kdist $b $A1 ratio=4.5 kdist=4:0.5,5:0.5; run $F s_rowsplit $b $S1 rowsplit=0.4:1; run $F s_kd2 $b $S1 kdist=4:0.9,5:0.1 bt_warm=0 float_prior=0.5; done
for b in sim hon; do run $F s_hsym $b $S1 $HSYM; run $F s_hasy $b $A1 $HASY; run $F s_horc $b $S1 honest=1 est=0; done
# full scale, seed 7, against round3/final.jsonl (sym_combo / asy_combo)
run $F f_r3sym sim $R3SYM seed=7 trials=8
run $F f_r3asy sim $R3ASY seed=7 trials=8
