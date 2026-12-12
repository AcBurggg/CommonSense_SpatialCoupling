#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper scale irregular column weights (3:0.3,8:0.7), w=0.05, seed 1, 2 trials
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
for R in 9.5 9.75; do
/tmp/cs/binary/bsim n=1010000 d=10000 matrix=sc kdist=3:0.3,8:0.7 wfrac=0.05 ratio=$R trials=2 threads=1 seed=1 iters=8000 lazy=1 giveup=400 tag=pkd >> pkd.jsonl
done
