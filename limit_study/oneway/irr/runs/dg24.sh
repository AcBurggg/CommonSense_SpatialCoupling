#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# why does n/d = 2.4 fail more often? the same size with the next-entry rule, the two table rates around it,
# and 2.4 with ten times the differences
D=$STUDY/oneway/irr
THREADS=4 bash $D/runs/tq.sh dg24.jsonl  24000 10000 24 111 "1.06" next
THREADS=4 bash $D/runs/tq.sh dg24.jsonl  21954 10000 24 112 "1.06" interp
THREADS=4 bash $D/runs/tq.sh dg24.jsonl  26345 10000 24 113 "1.06" interp
THREADS=4 bash $D/runs/tq.sh dg24.jsonl  24000 10000 24 114 "1.06" interp
THREADS=4 bash $D/runs/tq.sh dg24.jsonl 240000 100000 8 115 "1.06 1.045" interp
echo DG24_DONE
