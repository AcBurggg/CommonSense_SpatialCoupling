#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# fresh-seed repeat of mix P2 at paper scale (the ratios were chosen on seed 54)
D=$STUDY/oneway/irr
P2="2:0.2013,3:0.3498,7:0.2779,8:0.0043,16:0.0347,20:0.0743,40:0.0066,50:0.0327,100:0.0061,150:0.0123"
until ! pgrep -f "rob.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/q.sh h3p.jsonl "$P2" 1010000 10000 24 77 "8.45 8.40"
echo H3_DONE
