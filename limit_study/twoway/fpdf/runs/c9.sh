#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# 10000 vs 10000 with the repair pass: the eta0 = 1.08 line of c7.jsonl again (seed 45; two of its three
# runs were flagged for a triple coincidence), on six trials. The first three are the trials of that line.
D=$STUDY/twoway/fpdf
S8="2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116"
export THREADS=${THREADS:-3}
bash $D/runs/run.sh c9.jsonl n=1000000 a=10000 b=10000 c=8 eta0=1.08 trials=6 seed=45 giveup=100 iters=600 kd0=$S8 verbose=1 repair=1 2>> $D/runs/c9.err
echo C9_DONE
