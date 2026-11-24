#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# erasure finish (ef=1, after the other steps) on the small dense batches: the recorded ones first (same
# seeds as offgrid3.sh / dg24.sh / cyc1.sh), then lower cost ratios
D=$STUDY/oneway/irr
O=ef_test.jsonl
THREADS=4 bash $D/runs/tq.sh $O 24000 10000 8 100 "1.08 1.06 1.045" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 21954 10000 24 112 "1.06" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 26345 10000 24 113 "1.06" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 24000 10000 24 114 "1.06 1.045 1.03 1.02 1.01" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 20000 10000 24 121 "1.06 1.045 1.03 1.02 1.01" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 30000 10000 24 122 "1.06 1.045 1.03 1.02 1.01" interp cyc=1 ef=1
echo EF1_DONE
