#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# cost vs sketch ratio with oracle d (honest=1 est=0), seed 1 (tuning seed)
H=$STUDY/twoway/archive/honest
bash $H/runs/build.sh >/dev/null
export OUTF=$H/runs/curve.jsonl
for r in 5.5 6.5 7.5; do bash $H/runs/one.sh curve_sym_$r SYM seed=1 trials=8 threads=2 honest=1 est=0 ratio=$r max_attempts=1; done > $H/runs/curve_a.log &
for r in 5.75 7.0 8.0; do bash $H/runs/one.sh curve_sym_$r SYM seed=1 trials=8 threads=2 honest=1 est=0 ratio=$r max_attempts=1; done > $H/runs/curve_b.log
wait
for r in 4.5 5.0 6.0 6.5 7.0; do bash $H/runs/one.sh curve_asy_$r ASY seed=1 trials=8 threads=4 honest=1 est=0 ratio=$r max_attempts=1; done > $H/runs/curve_c.log
bash $H/runs/one.sh curve_sym_6.0 SYM seed=1 trials=8 threads=4 honest=1 est=0 ratio=6.0 max_attempts=1 >> $H/runs/curve_c.log
bash $H/runs/one.sh curve_asy_5.5 ASY seed=1 trials=8 threads=4 honest=1 est=0 ratio=5.5 max_attempts=1 >> $H/runs/curve_c.log
echo CURVEDONE
