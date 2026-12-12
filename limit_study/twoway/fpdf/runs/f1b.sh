#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
S8="2:0.1311,3:0.3601,6:0.1950,8:0.1716,20:0.1307,30:0.0116"
# final batches: sizes known, c = 6 (mix KS) and c = 8 with the redesigned mix S8
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=6 eta0=1.15 trials=48 seed=37 topup_max=6
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=6 eta0=1.13 trials=48 seed=73 topup_max=6
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.15 trials=48 seed=61 topup_max=6 kd0=$S8
bash $D/runs/run.sh f1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.13 trials=48 seed=74 topup_max=6 kd0=$S8
echo F1B_DONE
