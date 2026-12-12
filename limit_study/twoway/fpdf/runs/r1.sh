#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# repair pass (repair=1), three lines into r1.jsonl:
#   1, 2  a small instance dense enough for about 3.5 triple coincidences per run (2000 vs 6000, common
#         50000, c = 3), without and with the pass, same seeds
#   3     the headline line of f1.jsonl (1000 vs 1000, KS, eta0 1.15, seed 71: the same 48 trials) with the
#         pass, for its cost in runs where nothing is wrong
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
bash $D/runs/run.sh r1.jsonl n=50000 a=2000 b=6000 c=3 eta0=1.40 trials=32 seed=77 topup_max=4
bash $D/runs/run.sh r1.jsonl n=50000 a=2000 b=6000 c=3 eta0=1.40 trials=32 seed=77 topup_max=4 repair=1
bash $D/runs/run.sh r1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.15 trials=48 seed=71 topup_max=6 repair=1
echo R1_DONE
