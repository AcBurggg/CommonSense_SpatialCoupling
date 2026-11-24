#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# chain comparison with the one-step chain added, small dense batches
D=$STUDY/oneway/irr
O=cmp_dense_u.jsonl
export THREADS=3 ITERS=600 GIVEUP=100
bash $D/runs/tq.sh $O 24000 10000 24 143 "1.030 1.024 1.018" interp cmp=1 cyc=1 ef=1
bash $D/runs/tq.sh $O 30000 10000 24 145 "1.045 1.035 1.025" interp cmp=1 cyc=1 ef=1
bash $D/runs/tq.sh $O 20000 10000 24 141 "1.030 1.020 1.012" interp cmp=1 cyc=1 ef=1
bash $D/runs/tq.sh $O 21954 10000 24 142 "1.030 1.020 1.012" interp cmp=1 cyc=1 ef=1
bash $D/runs/tq.sh $O 26345 10000 24 144 "1.045 1.035 1.025" interp cmp=1 cyc=1 ef=1
echo CM1U_DONE
