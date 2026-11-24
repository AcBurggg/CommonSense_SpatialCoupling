#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# paper scale n=1M: dA=dB=10000 (sym) and dA=2000 dB=20000 (asym); seeds 7 and 13, 4 trials each.
#   or_* = honest=1 est=0 (its round3-view fields are round3's accounting; honest fields add retries/ack/h(B)/M1_A)
#   h_*  = honest=1 est=1 fully honest
H=$STUDY/twoway/archive/honest
source $H/runs/env.sh
export OUTF=$H/runs/results.jsonl
PS="n=1000000 dA=10000 dB=10000"; PA="n=1000000 dA=2000 dB=20000"
for s in 7 13; do
  bash $H/runs/one.sh paper_or_sym SYM $PS seed=$s trials=4 threads=4 honest=1 est=0
  bash $H/runs/one.sh paper_h_sym SYM $PS seed=$s trials=4 threads=4 honest=1 est=1 $PHSYM
  bash $H/runs/one.sh paper_or_asy ASY $PA seed=$s trials=4 threads=4 honest=1 est=0
  bash $H/runs/one.sh paper_h_asy ASY $PA seed=$s trials=4 threads=4 honest=1 est=1 $PHASY
done
echo PAPERDONE
