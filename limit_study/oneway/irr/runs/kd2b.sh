#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the dense-row cell that kd2a.sh did not finish, and the same cost with 64 dense rows (final build)
D=$STUDY/oneway/irr
# (run with the main source osim.cpp)
bash $D/runs/kd2.sh kd_dense2.jsonl 20000 10000 161 24 "0.996" ef_dense=128
bash $D/runs/kd2.sh kd_dense2.jsonl 20000 10000 161 24 "1.000" ef_dense=64
