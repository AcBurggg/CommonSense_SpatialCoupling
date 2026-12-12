#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# estimated sizes, final catch-up rule (top_slope=1, top_dead=0.05): repeats f2.sh lines 1-2 on the same seeds
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
for MG in 0 0.05; do
  bash $D/runs/run.sh f4.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=48 seed=51 est_sigma=0.1 margin=$MG topup_max=6
done
echo F4A_DONE
