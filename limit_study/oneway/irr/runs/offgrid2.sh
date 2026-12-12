#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# sparse rates in the middle between two table entries; fewer differences so that |B| stays below 8 million.
# Rows hold hundreds to thousands of elements here: BP is damped (damp=0.5).
D=$STUDY/oneway/irr
until ! pgrep -f "offgrid.sh" > /dev/null; do sleep 10; done
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl 3964000 10000 4 95 "1.08 1.06 1.045" interp damp=0.5
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl 4932500  5000 4 96 "1.10 1.08 1.06" interp damp=0.5
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl 7364000  3000 4 97 "1.12 1.10 1.08" interp damp=0.5
echo OFFGRID2_DONE
