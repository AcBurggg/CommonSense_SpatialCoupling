#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# Ethereum shape at 1/1000 scale (common 291,653; unique 340 / 570), small set first, c = 8, mixes EA / EC.
# (eth2.sh, the same at eta = 1.20 with 400 iterations and 6 top-ups, was stopped after 27 minutes without a
# finished batch: a trial that stalls costs up to an hour there.)
D=$STUDY/twoway/fpdf
export THREADS=6 ITERS=200
EA="2:0.0683,3:0.3176,6:0.2831,8:0.0790,12:0.0745,16:0.0819,30:0.0837,50:0.0119"
EC="2:0.0667,3:0.3066,6:0.2874,8:0.0771,12:0.0287,16:0.1336,20:0.0023,30:0.0396,50:0.0477,100:0.0103"
for E in 1.30 1.20; do
  bash $D/runs/ethrun.sh eth3.jsonl n=291653 a=340 b=570 c=8 eta0=$E trials=12 seed=111 topup_max=3 cold_retry=0 kd0=$EA
  bash $D/runs/ethrun.sh eth3.jsonl n=291653 a=340 b=570 c=8 eta0=$E trials=12 seed=112 topup_max=3 cold_retry=0 kd0=$EC
done
echo ETH3_DONE
