#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper-like scale (common 1M, 10000 vs 10000), final protocol (extension after every attempt, elimination
# finish), mix S8. First line repeats the seeds of c6.jsonl (which had one 10-message run).
D=$STUDY/twoway/fpdf
S8="2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116"
export THREADS=3
bash $D/runs/run.sh c7.jsonl n=1000000 a=10000 b=10000 c=8 eta0=1.10 trials=3 seed=42 giveup=100 iters=600 kd0=$S8 verbose=1 2>> $D/runs/c7.err
bash $D/runs/run.sh c7.jsonl n=1000000 a=10000 b=10000 c=8 eta0=1.12 trials=3 seed=44 giveup=100 iters=600 kd0=$S8 verbose=1 2>> $D/runs/c7.err
echo C7_DONE
