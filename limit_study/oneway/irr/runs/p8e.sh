#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper point 3 with the final table (n/d = 6): |A| = 1,000,000, |B \ A| = 200,000; runs after p8d.sh
D=$STUDY/oneway/irr
until ! pgrep -f "p8d.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 1200000 200000 6 82 "1.045 1.03 1.02" interp
echo P8E_DONE
