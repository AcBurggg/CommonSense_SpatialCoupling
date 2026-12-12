#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# batch e2: re-run of the c=4 line of batch c5 (3 final-check failures there) with the found-fingerprint
# resolution that settles a bucket from scratch
D=$STUDY/twoway/fpdf
export THREADS=${THREADS:-3}
bash $D/runs/run.sh e2.jsonl n=100000 a=1000 b=1000 c=4 eta0=1.15 trials=48 seed=38
echo E2_DONE
