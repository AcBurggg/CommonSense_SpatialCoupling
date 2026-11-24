#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1: finer sym ratio grid (24 trials); <=6-round candidates; asym SW choice check
source $STUDY/twoway/archive/tune/runs/common.sh
SYM24="n=100000 dA=1000 dB=1000 trials=24"; ASY24="n=100000 dA=200 dB=2000 trials=24 max_rounds=40"
for r in 6.125 6.375; do bash $R t24_sym_k4_r$r 1 $SYM24 $FM k=4 ratio=$r sw_alpha2=1.0; done
bash $R t24_asy_k4_r5.25_b0.85 1 $ASY24 $FM k=4 ratio=5.25 sw_alpha2=0.85
bash $R t24_asy_k4_r5.25_a1.09_b0.9 1 $ASY24 $FM k=4 ratio=5.25 sw_alpha=1.09 sw_alpha2=0.9
for r in 6.0 6.25 6.5; do bash $R rf_sym_k4_r${r}_sf0_a1.09_b1.05 1 $SYM $FM k=4 ratio=$r sa_float=0 sw_alpha=1.09 sw_alpha2=1.05; done
bash $R rf_sym_k4_r6.25_pq1_a1.09_b1.05 1 $SYM $FM k=4 ratio=6.25 later_pq=1 later_end=1 sw_alpha=1.09 sw_alpha2=1.05
bash $R rf_sym_k4_r6.75_pq2_a1.09_b1.05 1 $SYM $FM k=4 ratio=6.75 later_pq=2 later_end=1 sw_alpha=1.09 sw_alpha2=1.05
echo ALLDONE
