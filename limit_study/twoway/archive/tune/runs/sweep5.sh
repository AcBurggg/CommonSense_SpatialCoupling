#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# (a) small-scale stress: round3 points and new candidates, seeds 5 and 6, 64 trials each -> stress.jsonl
# (b) seed-1 rounds frontier: later_pq=2 + later_end=1, higher SW margins, at the candidate ratios
source $STUDY/twoway/archive/tune/runs/common.sh
for s in 5 6; do
  OUT=$T/runs/stress.jsonl bash $R st_sym_r3_r6.0 $s $SSYM $FM $R3S
  OUT=$T/runs/stress.jsonl bash $R st_sym_k4_r6.25 $s $SSYM $FM k=4 ratio=6.25 sw_alpha2=1.0
  OUT=$T/runs/stress.jsonl bash $R st_asy_r3_r5.5 $s $SASY $FM $R3A
  OUT=$T/runs/stress.jsonl bash $R st_asy_k4_r5.25 $s $SASY $FM k=4 ratio=5.25 sw_alpha2=0.8
done
PQ="later_pq=2 later_end=1"
for r in 6.0 6.25 6.5; do
  bash $R rf_sym_k4_r${r}_pq2 1 $SYM $FM k=4 ratio=$r sw_alpha2=1.0 $PQ
  bash $R rf_sym_k4_r${r}_pq2_a1.09_b1.05 1 $SYM $FM k=4 ratio=$r $PQ sw_alpha=1.09 sw_alpha2=1.05
done
bash $R rf_sym_k4_r6.25_pq2_a1.12_b1.3 1 $SYM $FM k=4 ratio=6.25 $PQ sw_alpha=1.12 sw_alpha2=1.3
bash $R rf_sym_k4_r6.25_sf0 1 $SYM $FM k=4 ratio=6.25 sw_alpha2=1.0 sa_float=0
for r in 5.25 5.5; do
  bash $R rf_asy_k4_r${r}_pq2 1 $ASY $FM k=4 ratio=$r sw_alpha2=0.8 $PQ
  bash $R rf_asy_k4_r${r}_pq2_a1.08_b0.9 1 $ASY $FM k=4 ratio=$r $PQ sw_alpha=1.08 sw_alpha2=0.9
done
echo ALLDONE
