#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# final evaluation, seeds 7/13/424242 x 8 trials (round3 rows are in repro.jsonl) + stress gates
source $STUDY/twoway/archive/tune/runs/common.sh
export OUT=$T/runs/final.jsonl
SB="k=4 ratio=6.25 sw_alpha=1.06 sw_alpha2=1.0"                     # sym fewest bytes
SR="k=4 ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05"         # sym <= 6 rounds
SM="k=4 ratio=6.25 later_pq=2 later_end=1 sw_alpha=1.09 sw_alpha2=1.05"  # sym frontier midpoint
AB="k=4 ratio=5.25 sw_alpha=1.06 sw_alpha2=0.85"                    # asym fewest bytes (also <= 6 rounds)
for s in 7 13 424242; do
  bash $R fin_sym_bytes $s $SYM $FM $SB
  bash $R fin_asy_bytes $s $ASY $FM $AB
  bash $R fin_sym_rounds $s $SYM $FM $SR
  bash $R fin_asy_r5.25_b0.8 $s $ASY $FM k=4 ratio=5.25 sw_alpha2=0.8
  bash $R fin_sym_mid $s $SYM $FM $SM
done
OUT=$T/runs/repro.jsonl bash $R sym_fm 7 $SYM $FM $R3S r1clip=0 later_pool=0
for s in 5 6; do
  OUT=$T/runs/stress.jsonl bash $R st_sym_rounds $s $SSYM $FM $SR
  OUT=$T/runs/stress.jsonl bash $R st_asy_bytes $s $SASY $FM $AB
done
echo ALLDONE
