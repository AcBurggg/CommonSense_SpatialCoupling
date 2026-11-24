#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# closed chains in the finishing step (ef_cw=1, NOTES_ERASURE.md section 10) at 100,000 differences, 1.02x:
#   the two runs of more1.sh that the one step alone did not settle (seed 301, runs 1 and 7), and
#   16 runs on a fresh seed.
# Output: cw_fix.jsonl (each job writes its own file first, so that lines cannot mix)
D=$STUDY/oneway/irr
T="one=1 ef_cw=1"
( THREADS=1 bash $D/runs/tq.sh cw_fix_1.tmp 1100000 100000 1 301 "1.02" interp $T skip=1 ) &
( THREADS=1 bash $D/runs/tq.sh cw_fix_2.tmp 1100000 100000 1 301 "1.02" interp $T skip=7 ) &
( THREADS=8 bash $D/runs/tq.sh cw_fix_3.tmp 1100000 100000 16 321 "1.02" interp $T ) &
wait
for i in 1 2 3; do cat $D/runs/cw_fix_$i.tmp >> $D/runs/cw_fix.jsonl; rm -f $D/runs/cw_fix_$i.tmp; done
echo CW1_DONE
