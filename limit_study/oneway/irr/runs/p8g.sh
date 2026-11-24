#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper points 4, 6, 7, 8 with the final table: |A| = 1,000,000, |B \ A| = 500K, 1.5M, 2M, 2.5M.
# From 1.5M on more than half of B is different: Bob decodes the 1,000,000 common elements instead.
D=$STUDY/oneway/irr
until ! pgrep -f "p8e.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 1500000  500000 4 83 "1.045 1.03" interp
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 2500000 1000000 4 85 "1.045 1.03" interp
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 3000000 1000000 4 86 "1.045 1.03" interp
THREADS=4 bash $D/runs/tq.sh paper8f.jsonl 3500000 1000000 4 87 "1.045 1.03" interp
echo P8G_DONE
