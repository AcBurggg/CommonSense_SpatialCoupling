#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the 1,500,000-difference point at 1.02x (the batch of ef5.sh that was stopped)
D=$STUDY/oneway/irr
THREADS=4 bash $D/runs/tq.sh ef_paper.jsonl 2500000 1000000 4 85 "1.02" interp cyc=1 ef=1
echo EF5C_DONE
