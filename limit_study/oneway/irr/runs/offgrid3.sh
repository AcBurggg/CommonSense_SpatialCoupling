#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# dense rates between table entries at 10,000 differences (the paper's own points use 100,000 and more),
# and n/d = 12.4 again with the final table
D=$STUDY/oneway/irr
XS="1.08 1.06 1.045"
THREADS=3 bash $D/runs/tq.sh offgrid3.jsonl 124000 10000 8 91 "$XS" interp
THREADS=3 bash $D/runs/tq.sh offgrid3.jsonl  50000 10000 8 98 "$XS" interp
THREADS=3 bash $D/runs/tq.sh offgrid3.jsonl  30000 10000 8 99 "$XS" interp
THREADS=3 bash $D/runs/tq.sh offgrid3.jsonl  24000 10000 8 100 "$XS" interp
THREADS=3 bash $D/runs/tq.sh offgrid3.jsonl  20000 10000 8 101 "$XS" interp
echo OFFGRID3_DONE
