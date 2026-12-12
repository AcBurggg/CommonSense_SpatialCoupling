#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the cycle finish (cyc=1) on the small dense batches that had failures,
# same seeds as offgrid3.sh / dg24.sh
D=$STUDY/oneway/irr
THREADS=3 bash $D/runs/tq.sh cyc_test.jsonl 24000 10000 8 100 "1.08 1.06 1.045" interp cyc=1
THREADS=3 bash $D/runs/tq.sh cyc_test.jsonl 21954 10000 24 112 "1.06" interp cyc=1
THREADS=3 bash $D/runs/tq.sh cyc_test.jsonl 26345 10000 24 113 "1.06" interp cyc=1
THREADS=3 bash $D/runs/tq.sh cyc_test.jsonl 20000 10000 24 121 "1.06 1.045" interp cyc=1
THREADS=3 bash $D/runs/tq.sh cyc_test.jsonl 30000 10000 24 122 "1.06 1.045" interp cyc=1
echo CYC1_DONE
