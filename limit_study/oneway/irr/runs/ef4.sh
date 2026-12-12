#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# erasure finish, inactivation version (ef=1): small dense batches down to low cost ratios, 24 runs each
D=$STUDY/oneway/irr
O=ef_low.jsonl
export THREADS=4 ITERS=600 GIVEUP=100
bash $D/runs/tq.sh $O 20000 10000 24 141 "1.012 1.008 1.004 1.000" interp cyc=1 ef=1
bash $D/runs/tq.sh $O 21954 10000 24 142 "1.020 1.012 1.006 1.000" interp cyc=1 ef=1
bash $D/runs/tq.sh $O 24000 10000 24 143 "1.030 1.024 1.018 1.012" interp cyc=1 ef=1
bash $D/runs/tq.sh $O 26345 10000 24 144 "1.045 1.035 1.025 1.015" interp cyc=1 ef=1
bash $D/runs/tq.sh $O 30000 10000 24 145 "1.045 1.035 1.025 1.015" interp cyc=1 ef=1
echo EF4_DONE
