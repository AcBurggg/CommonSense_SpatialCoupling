#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# does BP damping (damp=0.5) also help where the differences are not sparse? 1000 vs 1000, common 100K, c = 8,
# KS mix. Reference without damping (f1.jsonl): eta 1.13, seed 72: 48/48, 4.040 KB, 4.29 messages {4:42, 6:5, 8:1}.
D=$STUDY/twoway/fpdf
export THREADS=3
bash $D/runs/run.sh h1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.13 trials=48 seed=72 topup_max=6 damp=0.5
bash $D/runs/run.sh h1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.10 trials=48 seed=75 topup_max=6 damp=0.5
bash $D/runs/run.sh h1.jsonl n=100000 a=1000 b=1000 c=8 eta0=1.10 trials=48 seed=75 topup_max=6
# (only the first line finished; the batch was stopped because the first omp build oversubscribed the CPU)
echo H1_DONE
