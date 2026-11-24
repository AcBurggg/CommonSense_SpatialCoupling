#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# decoding speed (NOTES_2026-11-23.md section 3). bpl=0 is the layout in memory that every recorded run was
# made with, bpl=1 the row layout; bpt is the number of threads inside BP. A line with bpt= or bpl= also
# has avg_bp_secs, the time inside BP. Single runs, one after the other. Other jobs were running on the
# machine when this was recorded, so every setting of the first point is run three times and the least
# time counts.
#   1  the paper's first point (|B| = 1,010,000, 10,000 to find, 1.045x; seed 77, run 0), three times:
#      bpl=0 with 1 and 6 threads, bpl=1 with 1, 6 and 12 threads
#   2  one real-key part (2.28M entries, 132,000 to find, 1.03x): bpl=0 with 1 thread, bpl=1 with 1 and 6
#   3  the paper's largest point (|B| = 3,500,000, 2,500,000 different, 1.02x; seed 307, run 0): the same three
#   Output: speed.jsonl, in this order.
#   4  the 36 runs of the first point (one2.sh) again with bpl=1, six at a time: the layout must not change
#      how many runs are exact. Output: one_10k_bpl.jsonl
# Needs the part files of ../../twoway/fpdf/runs/eth_go_50d.sh for the real-key lines.
D=$STUDY/oneway/irr
PARTS=${PARTS:-$HOME/eth_parts_50d}
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
export THREADS=1
for REP in 1 2 3; do
  for S in "bpl=0 bpt=1" "bpl=0 bpt=6" "bpl=1 bpt=1" "bpl=1 bpt=6" "bpl=1 bpt=12"; do
    bash $D/runs/q.sh speed.jsonl "$P2" 1010000 10000 1 77 "8.45" one=1 ef_cw=1 $S
  done
done
for S in "bpl=0 bpt=1" "bpl=1 bpt=1" "bpl=1 bpt=6"; do
  bash $D/runs/real1.sh speed.jsonl $PARTS 0 0 b "1.03" ef_cw=1 $S
done
for S in "bpl=0 bpt=1" "bpl=1 bpt=1" "bpl=1 bpt=6"; do
  bash $D/runs/tq.sh speed.jsonl 3500000 1000000 1 307 "1.02" interp one=1 ef_cw=1 $S
done
export THREADS=6
bash $D/runs/q.sh one_10k_bpl.jsonl "$P2" 1010000 10000 24 77 "8.45" one=1 bpl=1
bash $D/runs/q.sh one_10k_bpl.jsonl "$P2" 1010000 10000 12 54 "8.45" one=1 bpl=1
echo SP1_DONE
