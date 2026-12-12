#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# Ethereum shape at 1/100 scale: common 2,916,526; unique 3,403 (older snapshot, sends message 1) and 5,701.
# 26M variables, about 6.5 GB per trial:  eth4.sh <mix-name> <eta0> <seed> <trials> <threads> [extra ...]
D=$STUDY/twoway/fpdf
EA="2:0.0683,3:0.3176,6:0.2831,8:0.0790,12:0.0745,16:0.0819,30:0.0837,50:0.0119"
EC="2:0.0667,3:0.3066,6:0.2874,8:0.0771,12:0.0287,16:0.1336,20:0.0023,30:0.0396,50:0.0477,100:0.0103"
ED="2:0.0662,3:0.3034,6:0.2841,8:0.0754,12:0.0335,16:0.1269,30:0.0483,50:0.0353,100:0.0268"
EG="2:0.0410,3:0.3485,6:0.2216,8:0.1583,16:0.0781,20:0.0847,50:0.0627,100:0.0051"
EH="3:0.4101,6:0.1505,8:0.2203,16:0.0484,20:0.1046,50:0.0613,100:0.0047"
MIX=${!1}; E=$2; SEED=$3; TR=$4; export THREADS=$5 ITERS=${ITERS:-200}; shift 5
bash $D/runs/ethrun.sh eth4.jsonl n=2916526 a=3403 b=5701 c=8 eta0=$E trials=$TR seed=$SEED topup_max=3 kd0=$MIX "$@"
echo ETH4_DONE
