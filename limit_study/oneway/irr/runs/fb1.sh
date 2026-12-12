#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the second message, both kinds (NOTES_2026-11-23.md section 1): nine runs that failed with one message, again
# with the fallback on. topup=0.01: when BP did not get going, 1 % more rows of the same sketch.
# topup_chk=0.01: when BP converged and a few elements are wrong, a check block of 1 % of the rows in which
# every element takes one row. Bob picks the kind from the number of unsatisfied rows. skip=<t> with one
# trial repeats run t of the original batch, so the first message is the same.
#   1     real keys, part 6, the newer snapshot's side, 1.02x   (real3.sh: 3 rows unsatisfied, 33 wrong)
#   2, 3  real keys, parts 5 and 6, the older snapshot's side, 1.02x   (real3.sh: BP did not get going)
#   4     n/d = 396, 10,000 differences, 1.08x, seed 95, run 3   (offgrid2.sh: 1 row unsatisfied, 16 wrong)
#   5-7   10,000 differences at 8.40 rows (1.039x), seed 77, runs 6, 13, 18   (h3.sh)
#   8     10,000 differences at 8.30 rows (1.027x), seed 88, run 6   (sc1.sh: 900 rows unsatisfied)
#   9     10,000 differences at 8.45 rows (1.045x), seed 77, run 20   (one2.sh: BP did not get going)
# Output: fallback.jsonl, in this order (each job writes its own file first, so that lines cannot mix).
# Needs the part files of ../../twoway/fpdf/runs/eth_go_50d.sh in $HOME/eth_parts_50d (or PARTS=<folder>).
D=$STUDY/oneway/irr
PARTS=${PARTS:-$HOME/eth_parts_50d}
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
F="ef_cw=1 topup=0.01 topup_chk=0.01"
export THREADS=1
( bash $D/runs/real1.sh fallback_1.tmp $PARTS 6 6 b "1.02" $F ) &
( bash $D/runs/real1.sh fallback_2.tmp $PARTS 5 5 a "1.02" $F ) &
( bash $D/runs/real1.sh fallback_3.tmp $PARTS 6 6 a "1.02" $F ) &
( bash $D/runs/tq.sh fallback_4.tmp 3964000 10000 1 95 "1.08" interp damp=0.5 one=1 $F skip=3 ) &
( bash $D/runs/q.sh fallback_5.tmp "$P2" 1010000 10000 1 77 "8.40" one=1 $F skip=6 ) &
( bash $D/runs/q.sh fallback_6.tmp "$P2" 1010000 10000 1 77 "8.40" one=1 $F skip=13 ) &
( bash $D/runs/q.sh fallback_7.tmp "$P2" 1010000 10000 1 77 "8.40" one=1 $F skip=18 ) &
( bash $D/runs/q.sh fallback_8.tmp "$P2" 1010000 10000 1 88 "8.30" one=1 iters=3000 giveup=300 $F skip=6 ) &
( bash $D/runs/q.sh fallback_9.tmp "$P2" 1010000 10000 1 77 "8.45" one=1 $F skip=20 ) &
wait
for i in 1 2 3 4 5 6 7 8 9; do cat $D/runs/fallback_$i.tmp >> $D/runs/fallback.jsonl; rm -f $D/runs/fallback_$i.tmp; done
echo FB1_DONE
