#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# hill-climb irregular column-weight mixes for uncoupled q=2 BP (DE objective), two starting points
cd $STUDY/oneway/theory/runs
export OPT_EVALS=${2:-300}
S=${1:-A}
if [ $S = Q4 ]; then
bash de.sh mode=opt q=4 nd=101 r=6.0 N=10000 iters=400 stall=150 seed=21 \
  kdist=2:0,3:0,4:0,5:1,6:0,8:0,12:0,16:0,20:0,30:0 2> ../raw/opt_q4.log >> ../raw/opt_q4.jsonl
elif [ $S = A ]; then
bash de.sh mode=opt q=2 nd=101 r=11.7 N=10000 iters=400 stall=150 seed=11 \
  kdist=2:0,3:0,4:0,5:1,6:0,8:0,12:0,16:0,20:0,30:0 2> ../raw/opt_q2_A.log >> ../raw/opt_q2.jsonl
else
bash de.sh mode=opt q=2 nd=101 r=11.7 N=10000 iters=400 stall=150 seed=12 \
  kdist=2:0.15,3:0.35,4:0,5:0,6:0.2,8:0.15,12:0,16:0.15,20:0,30:0 2> ../raw/opt_q2_B.log >> ../raw/opt_q2.jsonl
fi
echo DONE
# chain Q4 (q = 4), invoked as: bash run_opt.sh Q4 EVALS
