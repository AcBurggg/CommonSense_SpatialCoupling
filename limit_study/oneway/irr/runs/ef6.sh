#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# erasure finish alone after BP (ef=3: no flip search, no cycle step, no LLR-based elimination), same batches
# and seeds as ef4.sh, to see whether it replaces the other steps at dense rates
D=$STUDY/oneway/irr
export THREADS=3 ITERS=600 GIVEUP=100
O=ef_only.jsonl
bash $D/runs/tq.sh $O 21954 10000 24 142 "1.020" interp ef=3
bash $D/runs/tq.sh $O 24000 10000 24 143 "1.030 1.024" interp ef=3
bash $D/runs/tq.sh $O 26345 10000 24 144 "1.045 1.035 1.025" interp ef=3
bash $D/runs/tq.sh $O 30000 10000 24 145 "1.045 1.035 1.025" interp ef=3
echo EF6_DONE
