#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper point 5: |A| = 1,000,000, |B \ A| = 1,000,000 (n/d = 2, half of B different), end-point mix of the table
D=$STUDY/oneway/irr
until ! pgrep -f "p8c.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 2000000 1000000 4 84 "1.06 1.045 1.03" interp
echo P8D_DONE
