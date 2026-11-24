#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small-scale stress, 2 x 64 trials: round3 point (flags off) and the honest point
H=$STUDY/twoway/archive/honest
source $H/runs/env.sh
bash $H/runs/build.sh >/dev/null
export OUTF=$H/runs/results.jsonl
SS="n=20000 dA=200 dB=200"; SA="n=20000 dA=40 dB=400"
for s in 101 202; do
  bash $H/runs/one.sh stress_r3_sym SYM $SS seed=$s trials=64 threads=4
  bash $H/runs/one.sh stress_h_sym SYM $SS seed=$s trials=64 threads=4 honest=1 est=1 $HSYM
  bash $H/runs/one.sh stress_r3_asy ASY $SA seed=$s trials=64 threads=4
  bash $H/runs/one.sh stress_h_asy ASY $SA seed=$s trials=64 threads=4 honest=1 est=1 $HASY
done
echo STRESSDONE
