#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# erasure finish at the paper's dense one-way points (1,000,000 common elements; 500,000 to 2,500,000
# differences), same seeds as paper8f/paper8h. Output: ef_paper.jsonl
D=$STUDY/oneway/irr
O=ef_paper.jsonl
THREADS=4 bash $D/runs/tq.sh $O 1500000  500000 4 83 "1.03" interp cyc=1 ef=1
THREADS=3 bash $D/runs/tq.sh $O 2000000 1000000 4 84 "1.02 1.012" interp cyc=1 ef=1 ef_mem=2000
THREADS=4 bash $D/runs/tq.sh $O 3000000 1000000 4 86 "1.03" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 3500000 1000000 4 87 "1.03" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 2500000 1000000 4 85 "1.02" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 1500000  500000 4 83 "1.02" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 3000000 1000000 4 86 "1.02" interp cyc=1 ef=1
THREADS=4 bash $D/runs/tq.sh $O 3500000 1000000 4 87 "1.02" interp cyc=1 ef=1
echo EF5_DONE
