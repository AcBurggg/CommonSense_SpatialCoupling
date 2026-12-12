#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the 1,000,000-difference point without BP again, with the one-step option (seeds of kd4.sh)
D=$STUDY/oneway/irr
THREADS=3 bash $D/runs/kd2.sh kd_big_one.jsonl 2000000 1000000 172 6 "1.005" ef_dense=64 ef_mem=3000 ef_imax=20000 one=1
