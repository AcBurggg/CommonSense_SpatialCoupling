#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# DE: uncoupled BP thresholds (n/d = 101), k = 4,5,6,8
cd $STUDY/oneway/archive/binary/runs || exit 1
[ -x /tmp/cs/binary/de ] && [ ../de.cpp -ot /tmp/cs/binary/de ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/binary/de ../de.cpp || exit 1
ps -o pid,args -C bsim
OUT=de_unc.jsonl
for K in 4 5 6 8; do for R in 10.5 11 11.5 12 12.5 13; do
  /tmp/cs/binary/de mode=unc k=$K ratio=$R N=100000 iters=400 >> $OUT
done; done
