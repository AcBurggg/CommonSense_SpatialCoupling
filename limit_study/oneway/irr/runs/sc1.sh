#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# spatial coupling on top of the final sketch: the paper's first point (|B| = 1,010,000, 10,000 to find) with
# the table's mix, once as in the method (rows anywhere) and once with the first study's coupling added (every
# element's rows inside a window of 5 % of the sketch, matrix=sc wfrac=0.05). Same seed, eight runs a line, at
# 8.45 and 8.30 rows per missing element (1.045x and 1.027x). A coupled sketch decodes in a wave, so BP gets
# more iterations in every line. Output: sc_on_irr.jsonl
D=$STUDY/oneway/irr
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
export THREADS=${THREADS:-4}
bash $D/runs/q.sh sc_on_irr.jsonl "$P2" 1010000 10000 8 88 "8.45 8.30" one=1 iters=3000 giveup=300
bash $D/runs/q.sh sc_on_irr.jsonl "$P2" 1010000 10000 8 88 "8.45 8.30" one=1 iters=3000 giveup=300 matrix=sc wfrac=0.05
# control: the coupled sketch with 5 % more rows (8.90 = 8.45 / 0.95, 1.10x), so that its middle part has
# the rows the uncoupled sketch has at 8.45
bash $D/runs/q.sh sc_on_irr.jsonl "$P2" 1010000 10000 8 88 "8.90" one=1 iters=3000 giveup=300 matrix=sc wfrac=0.05
echo SC1_DONE
