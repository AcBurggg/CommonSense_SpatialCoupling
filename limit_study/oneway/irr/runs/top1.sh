#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the second message: the runs that failed with one message, again with the fallback switched on.
# topup=0.01: when the check fails Bob asks for more and Alice sends 1 % more rows of the same sketch, at most
# three times. skip=<t> with one trial repeats trial t of the original batch, so the first message is the same.
#   100,000 differences at 1.02x, seed 301, trials 1 and 7     (paper_more.jsonl, more1.sh)
#   10,000 differences at 1.045x, seed 77, trial 20            (one_10k.jsonl, one2.sh)
#   n/d = 396 at 1.08x, seed 95, trial 3                       (offgrid.jsonl, offgrid2.sh; failed with the
#                                                               older finishing steps)
# Output: top_up.jsonl (one line per run; each job writes its own file first, so that lines cannot mix)
D=$STUDY/oneway/irr
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
T="one=1 topup=0.01 topup_max=3"
export THREADS=1
( bash $D/runs/tq.sh top_up_1.tmp 1100000 100000 1 301 "1.02" interp $T skip=1 ) &
( bash $D/runs/tq.sh top_up_2.tmp 1100000 100000 1 301 "1.02" interp $T skip=7 ) &
( bash $D/runs/q.sh  top_up_3.tmp "$P2" 1010000 10000 1 77 "8.45" $T skip=20 ) &
( bash $D/runs/tq.sh top_up_4.tmp 3964000 10000 1 95 "1.08" interp damp=0.5 $T skip=3 ) &
wait
for i in 1 2 3 4; do cat $D/runs/top_up_$i.tmp >> $D/runs/top_up.jsonl; rm -f $D/runs/top_up_$i.tmp; done
echo TOP1_DONE
