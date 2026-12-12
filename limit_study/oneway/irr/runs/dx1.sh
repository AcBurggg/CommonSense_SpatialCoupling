#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the small recorded failures again, one trial each, with their wrong sets described
D=$STUDY/oneway/irr
bash $D/runs/tqv.sh 24000 10000 5 100 1.08 interp cyc=1
bash $D/runs/tqv.sh 24000 10000 3 100 1.06 interp cyc=1
bash $D/runs/tqv.sh 24000 10000 7 100 1.06 interp cyc=1
bash $D/runs/tqv.sh 24000 10000 1 100 1.045 interp cyc=1
bash $D/runs/tqv.sh 26345 10000 15 113 1.06 interp cyc=1
echo DX1_DONE
