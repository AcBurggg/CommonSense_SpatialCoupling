#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the 100,000-difference point again after more1.sh found 6 of 8 at 1.02: eight runs on another fresh seed
# at 1.03 and eight at 1.02 (one=1). Output: paper_more.jsonl
D=$STUDY/oneway/irr
THREADS=4 bash $D/runs/tq.sh paper_more.jsonl 1100000 100000 8 311 "1.03 1.02" interp one=1
echo MORE2_DONE
