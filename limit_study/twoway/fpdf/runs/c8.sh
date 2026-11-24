#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-like scale, mix S8, lower overhead (written to c7.jsonl)
D=$STUDY/twoway/fpdf
S8="2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116"
export THREADS=3
bash $D/runs/run.sh c7.jsonl n=1000000 a=10000 b=10000 c=8 eta0=1.08 trials=3 seed=45 giveup=100 iters=600 kd0=$S8 verbose=1 2>> $D/runs/c7.err
echo C8_DONE
