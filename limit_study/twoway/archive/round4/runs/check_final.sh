#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/twoway/archive/round4/runs
for s in 7 13 424242; do
  python3 ../cmp.py final.jsonl r3_sym ../../round3/runs/final.jsonl sym_combo $s
  python3 ../cmp.py final.jsonl r3_asy ../../round3/runs/final.jsonl asy_combo $s
  python3 ../cmp.py final.jsonl ref_bt_sym ../../irregular/runs/final.jsonl bt_sym $s
  python3 ../cmp.py final.jsonl st_asy ../../tune/runs/final.jsonl fin_asy_bytes $s
done
