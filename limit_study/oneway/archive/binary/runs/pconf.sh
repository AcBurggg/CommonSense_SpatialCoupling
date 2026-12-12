#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper scale confirmation, fresh seed: usage pconf.sh SEED K WF RATIO TRIALS [extra]
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
/tmp/cs/binary/bsim n=1010000 d=10000 matrix=sc k=$2 wfrac=$3 ratio=$4 trials=$5 threads=1 seed=$1 iters=8000 lazy=1 giveup=400 $6 tag=pconf >> pconf.jsonl
