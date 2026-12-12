#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
KA="2:0.0989,3:0.4343,5:0.1188,6:0.1183,8:0.0392,12:0.0854,16:0.0342,20:0.0065,30:0.0606,50:0.0037,100:0.0002"
# final batches: asymmetric 200 vs 2000, sizes known and estimated
bash $D/runs/run.sh f3.jsonl n=100000 a=200 b=2000 c=48 eta0=1.15 trials=24 seed=21 topup_max=6 kd0=$KA
bash $D/runs/run.sh f3.jsonl n=100000 a=200 b=2000 c=48 eta0=1.10 trials=24 seed=22 topup_max=6 kd0=$KA
bash $D/runs/run.sh f3.jsonl n=100000 a=200 b=2000 c=48 eta0=1.15 trials=24 seed=53 est_sigma=0.1 margin=0 topup_max=6 kd0=$KA
bash $D/runs/run.sh f3.jsonl n=100000 a=200 b=2000 c=48 eta0=1.15 trials=24 seed=53 est_sigma=0.1 margin=0.10 topup_max=6 kd0=$KA
echo F3_DONE
