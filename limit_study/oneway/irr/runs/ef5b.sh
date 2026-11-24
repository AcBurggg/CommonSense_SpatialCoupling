#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the last three batches of ef5.sh side by side (ef5.sh itself is stopped after its current batch)
D=$STUDY/oneway/irr
for p in $(pgrep -f "ef5.sh"); do kill $p 2>/dev/null; done
O=ef_paper.jsonl
THREADS=3 bash $D/runs/tq.sh $O 1500000  500000 4 83 "1.02" interp cyc=1 ef=1 &
THREADS=3 bash $D/runs/tq.sh $O 3000000 1000000 4 86 "1.02" interp cyc=1 ef=1 &
THREADS=3 bash $D/runs/tq.sh $O 3500000 1000000 4 87 "1.02" interp cyc=1 ef=1 &
wait
echo EF5B_DONE
