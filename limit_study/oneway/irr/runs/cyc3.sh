#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# cycle finish on the other two large batches with a miss: 2,000,000 and 2,500,000 differences at 1.03x
D=$STUDY/oneway/irr
until ! pgrep -f "cyc2.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/tq.sh cyc_big.jsonl 3000000 1000000 4 86 "1.03" interp cyc=1
THREADS=4 bash $D/runs/tq.sh cyc_big.jsonl 3500000 1000000 4 87 "1.03" interp cyc=1
echo CYC3_DONE
