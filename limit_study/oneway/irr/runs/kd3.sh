#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# no BP at all at the paper's 1,000,000-difference point (|B| = 2,000,000, half different): every column
# unknown, 64 dense rows; how many columns have to be inactivated and how long it takes
D=$STUDY/oneway/irr
export THREADS=1
bash $D/runs/kd2.sh kd_big.jsonl 2000000 1000000 171 2 "1.012 1.008 1.005" ef_dense=64 ef_mem=3000 ef_imax=20000 verbose=1 > $D/runs/kd3.out 2>&1
echo KD3_DONE
