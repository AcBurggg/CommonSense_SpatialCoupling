#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# estimated sizes, final catch-up rule: repeats f2.sh lines 3-4 on the same seeds
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
bash $D/runs/run.sh f4.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=48 seed=51 est_sigma=0.1 margin=0.10 topup_max=6
bash $D/runs/run.sh f4.jsonl n=100000 a=1000 b=1000 c=6 eta0=1.15 trials=48 seed=54 est_sigma=0.1 margin=0.05 topup_max=6
echo F4B_DONE
