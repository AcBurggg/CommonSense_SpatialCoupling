#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the cycle finish on the two large batches that had a wrong set with all rows satisfied:
# 500,000 differences at 1.03x (seed 83) and 2,000,000 differences at 1.045x (seed 86)
D=$STUDY/oneway/irr
THREADS=4 bash $D/runs/tq.sh cyc_big.jsonl 1500000  500000 4 83 "1.03" interp cyc=1
THREADS=4 bash $D/runs/tq.sh cyc_big.jsonl 3000000 1000000 4 86 "1.045" interp cyc=1
echo CYC2_DONE
