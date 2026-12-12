#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# df/sim with every new flag off must reproduce round4/sim field for field (avg_secs excluded)
source $STUDY/twoway/archive/df/runs/env.sh
build
OUT=$D/runs/repro.jsonl; : > $OUT
cmp_one() {
  local tag=$1; shift
  local a b
  a=$($R4 "$@" | sed 's/"avg_secs":[0-9.]*,//')
  b=$($BIN "$@" | sed 's/"avg_secs":[0-9.]*,//')
  echo "{\"tag\":\"r4_$tag\",${a#\{}" >> $OUT
  echo "{\"tag\":\"df_$tag\",${b#\{}" >> $OUT
  local na=$(echo "$a" | tr ',' '\n' | wc -l)
  if [ "$a" == "$b" ]; then echo "$tag IDENTICAL ($na fields)"; else echo "$tag DIFFER"; diff <(echo "$a" | tr ',' '\n') <(echo "$b" | tr ',' '\n') | head; fi
}
cmp_one sym_s1 $SYM trials=3 threads=3 seed=1 trace=1
cmp_one asym_s1 $ASYM trials=3 threads=3 seed=1 trace=1
cmp_one hsym_s1 $SYM $HSYM trials=3 threads=3 seed=1
cmp_one small_sym_s5 n=20000 dA=200 dB=200 k=4 $FM ratio=6.125 sw_alpha2=1.0 bt_warm=0 float_prior=0.5 trials=12 threads=3 seed=5
echo DONE
