#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# robustness: mix P2 (designed for n/d = 101) used at other difference rates, d = 10000
D=$STUDY/oneway/irr
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
# limits (bits per difference): n/d=51 7.094, 71 7.577, 141 8.578, 201 9.091
THREADS=3 bash $D/runs/q.sh rob.jsonl "$P2" 510000 10000 6 71 "7.45 7.66"
THREADS=3 bash $D/runs/q.sh rob.jsonl "$P2" 710000 10000 6 72 "7.96 8.18"
THREADS=3 bash $D/runs/q.sh rob.jsonl "$P2" 1410000 10000 6 73 "9.01 9.26"
THREADS=3 bash $D/runs/q.sh rob.jsonl "$P2" 2010000 10000 6 74 "9.55 9.82 10.18"
echo ROB_DONE
