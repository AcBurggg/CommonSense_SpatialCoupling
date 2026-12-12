#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
# final batches (protocol with the repeated second-bit extension and the elimination finish): sizes known, c = 8
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=48 seed=35 topup_max=6
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.15 trials=48 seed=71 topup_max=6
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.13 trials=48 seed=72 topup_max=6
echo F1A_DONE
