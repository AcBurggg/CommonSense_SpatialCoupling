#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper point 2 again with the final table entries (n/d = 11): |A| = 1,000,000, |B \ A| = 100,000
D=$STUDY/oneway/irr
THREADS=3 bash $D/runs/tq.sh paper8f.jsonl 1100000 100000 6 81 "1.045 1.03 1.02" interp
echo P8C_DONE
