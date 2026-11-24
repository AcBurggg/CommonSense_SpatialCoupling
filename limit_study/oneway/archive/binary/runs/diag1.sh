#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
cd $STUDY/oneway/archive/binary/runs || exit 1
bash build.sh || exit 1
/tmp/cs/binary/de mode=sc k=5 ratio=9.5 wfrac=0.05 w=4 N=10000 iters=1500 2>de_sc_N10k.log >> de_sc.jsonl &
/tmp/cs/binary/bsim n=1010000 d=10000 trials=1 threads=1 matrix=sc wfrac=0.05 ratio=10 k=5 iters=4000 seed=1 verbose=2 lazy=1 eps=1e-4 giveup=300 tag=diag_paper_r10 2> diag_r10.log >> timing.jsonl
wait
