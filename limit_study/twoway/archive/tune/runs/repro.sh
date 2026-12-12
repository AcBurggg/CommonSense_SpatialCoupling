#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# round3 best commands from this binary on seeds 7/13/424242 -> compare with round3/final.jsonl
source $STUDY/twoway/archive/tune/runs/common.sh
export OUT=$T/runs/repro.jsonl
for s in 7 13 424242; do
  bash $R sym_r3 $s $SYM $FM $R3S
  bash $R asy_r3 $s $ASY $FM $R3A
done
echo ALLDONE
