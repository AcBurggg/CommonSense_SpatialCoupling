#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
# final batches: difference sizes estimated (lognormal, sigma 0.1, independent for a and b; estimator not charged)
for MG in 0 0.05 0.10; do
  bash $D/runs/run.sh f2.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.17 trials=48 seed=51 est_sigma=0.1 margin=$MG topup_max=6
done
bash $D/runs/run.sh f2.jsonl n=100000 a=1000 b=1000 c=6 eta0=1.15 trials=48 seed=54 est_sigma=0.1 margin=0.05 topup_max=6
echo F2_DONE
