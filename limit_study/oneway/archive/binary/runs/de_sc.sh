#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# DE: coupled chain (discrete approx. of continuous window), asymptotic thresholds
cd $STUDY/oneway/archive/binary/runs || exit 1
[ -x /tmp/cs/binary/de ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/binary/de ../de.cpp || exit 1
OUT=de_sc.jsonl
K=$1; shift
for R in "$@"; do
  /tmp/cs/binary/de mode=sc k=$K ratio=$R wfrac=0.05 w=4 N=2000 iters=1500 2>/dev/null >> $OUT
done
