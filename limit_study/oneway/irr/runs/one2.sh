#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the paper's first point (|B| = 1,010,000, 10,000 to find) with the method as the report describes it
# (one=1): the 36 runs behind the 1.045x of the table (the table's mix for this rate at 8.45 rows per missing
# element, seeds 77 and 54, as h3.sh and h2.sh), which were first measured with the older chain of finishing
# steps. Output: one_10k.jsonl
D=$STUDY/oneway/irr
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
export THREADS=${THREADS:-4}
bash $D/runs/q.sh one_10k.jsonl "$P2" 1010000 10000 24 77 "8.45" one=1
bash $D/runs/q.sh one_10k.jsonl "$P2" 1010000 10000 12 54 "8.45" one=1
echo ONE2_DONE
