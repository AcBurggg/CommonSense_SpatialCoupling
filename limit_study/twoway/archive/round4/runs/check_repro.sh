#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/twoway/archive/round4/runs
python3 ../summ.py repro.jsonl
for p in "s_r3sym r3" "s_r3asy r3" "s_bt r3" "s_kdist irr" "s_rowsplit irr" "s_kd2 irr" "s_hsym hon" "s_hasy hon" "s_horc hon"; do
  set -- $p; grep -q "\"tag\":\"$1\",\"bin\":\"$2\"" repro.jsonl && python3 ../cmp.py repro.jsonl $1@sim repro.jsonl $1@$2
done
for s in 7 13 424242; do
  grep -q "\"f_r3sym\".*\"seed\":$s," repro.jsonl && python3 ../cmp.py repro.jsonl f_r3sym ../../round3/runs/final.jsonl sym_combo $s
  grep -q "\"f_r3asy\".*\"seed\":$s," repro.jsonl && python3 ../cmp.py repro.jsonl f_r3asy ../../round3/runs/final.jsonl asy_combo $s
done
