#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/oneway/irr
# (run with the main source osim.cpp)
bash $D/runs/kd2.sh kd_dense.jsonl 20000 10000 161 24 "1.012 1.008 1.004"
bash $D/runs/kd2.sh kd_dense.jsonl 20000 10000 161 24 "1.008 1.004 1.000" ef_dense=64
bash $D/runs/kd2.sh kd_dense.jsonl 20000 10000 161 24 "1.004 1.000 0.996" ef_dense=128
