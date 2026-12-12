#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final numbers on seeds 7 / 13 / 424242, trials=8, all from the honest binary:
#   r3_*  = round3's best commands, new flags off (must equal round3/final.jsonl)
#   or_*  = honest=1 est=0: oracle d, but retries, verdict ack, h(B), first message counted
#   h_*   = honest=1 est=1: fully honest (PSE pre-message, estimated d, abort, retries)
H=$STUDY/twoway/archive/honest
source $H/runs/env.sh
bash $H/runs/build.sh >/dev/null
export OUTF=$H/runs/results.jsonl
HS="honest=1 est=1 $HSYM"
HA="honest=1 est=1 $HASY"
for s in 7 13 424242; do
  bash $H/runs/one.sh r3_sym SYM seed=$s trials=8 threads=4 trace=1
  bash $H/runs/one.sh r3_asy ASY seed=$s trials=8 threads=4 trace=1
  bash $H/runs/one.sh or_sym SYM seed=$s trials=8 threads=4 honest=1 est=0
  bash $H/runs/one.sh or_asy ASY seed=$s trials=8 threads=4 honest=1 est=0
  bash $H/runs/one.sh h_sym SYM seed=$s trials=8 threads=4 $HS
  bash $H/runs/one.sh h_asy ASY seed=$s trials=8 threads=4 $HA
done
echo FINALDONE
