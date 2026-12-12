#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# no BP at the 1,000,000-difference point, more seeds and lower ratios (64 dense rows)
D=$STUDY/oneway/irr
export THREADS=2
bash $D/runs/kd2.sh kd_big.jsonl 2000000 1000000 172 6 "1.005 1.003 1.002 1.001" ef_dense=64 ef_mem=3000 ef_imax=20000 verbose=1 > $D/runs/kd4.out 2>&1
echo KD4_DONE
