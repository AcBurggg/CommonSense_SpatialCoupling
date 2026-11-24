#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper point 8 (|B \ A| = 2,500,000, |B| = 3,500,000; Bob decodes the 1,000,000 common elements), started
# separately so that it runs beside p8g.sh
D=$STUDY/oneway/irr
THREADS=4 bash $D/runs/tq.sh paper8h.jsonl 3500000 1000000 4 87 "1.045 1.03" interp
echo P8H_DONE
