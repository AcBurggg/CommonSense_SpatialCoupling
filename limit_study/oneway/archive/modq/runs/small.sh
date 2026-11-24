#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small scale (n=101000, d=1000), 16 trials. env: SEED (777), OUT (small_confirm.jsonl). args: configs
cd $STUDY/oneway/archive/modq/runs || exit 1
export BIN=${BIN:-/tmp/cs/modq/msim_v4}; bash build.sh || exit 1
OUT=${OUT:-small_confirm.jsonl}
B="n=100000 d=1000 trials=${TRIALS:-16} seed=${SEED:-777} threads=3 decoder=bp lazy=1 warm=1 dec_sure=25 dec_frac=0 bp_iters=40 bp_rounds=300"
for a in "$@"; do
  line=$($BIN $B $a); echo "$line" >> $OUT
  echo "$a -> $(echo "$line" | grep -o '"success":[0-9]*,"zero_residual":[0-9]*,"silent_errors":[0-9]*,"fail_trials":"[0-9,]*","avg_secs":[0-9.]*,"max_secs":[0-9.]*') raw_over_lb=$(echo "$line" | grep -o '"raw_over_lb":[0-9.]*' | cut -d: -f2) derr=$(echo "$line" | grep -o '"max_d_relerr":[0-9.]*' | cut -d: -f2)"
done
echo SMALL_DONE
