#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# fine = 3 (element-keyed third message), x1 = 128: six seeds, Ethereum 1/100 shape
D=$STUDY/twoway/archive/c2f
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
W3="3:0.55,4:0.15,7:0.12,8:0.05,16:0.03,20:0.06,40:0.02,70:0.02"
/tmp/cs/c2f/c2f n=2916526 a=3403 b=5701 trials=6 threads=3 seed=101 verbose=1 damp=0.5 fine=3 T=16 topup_max=2 omp=1 bg3=1 kd1=$P2 kd3=$W3 x1=128 eta1=1.12 eta3=1.25 > $D/runs/e1.jsonl 2> $D/runs/e1.err
echo T12_DONE >> $D/runs/e1.err
