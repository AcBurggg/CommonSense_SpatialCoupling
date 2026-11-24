#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper scale (n=1.01M, d=10K). env: TRIALS (3), SEED (1), OUT (paper1.jsonl), BIN. args: one quoted config per run
cd $STUDY/oneway/archive/modq/runs || exit 1
export BIN=${BIN:-/tmp/cs/modq/msim_v4}; bash build.sh || exit 1
OUT=${OUT:-paper1.jsonl}
B="n=1000000 d=10000 trials=${TRIALS:-3} seed=${SEED:-1} threads=3 decoder=bp lazy=1 warm=1 dec_sure=25 dec_frac=0 bp_iters=40 bp_rounds=400"
run() { line=$($BIN $B "$@"); echo "$line" >> $OUT; echo "$* -> $(echo "$line" | grep -o '"success":[0-9]*,"zero_residual":[0-9]*,"silent_errors":[0-9]*,"fail_trials":"[0-9,]*","avg_secs":[0-9.]*,"max_secs":[0-9.]*')  raw_over_lb=$(echo "$line" | grep -o '"raw_over_lb":[0-9.]*' | cut -d: -f2)"; }
for a in "$@"; do run $a; done
echo PAPER_DONE
