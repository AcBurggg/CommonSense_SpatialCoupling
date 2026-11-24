#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# rates in the middle between two table entries (n/d = 101 * 1.2^(k+1/2)), 10,000 differences, interpolated mix
D=$STUDY/oneway/irr
XS="1.08 1.06 1.045"
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl  124000 10000 8 91 "$XS" interp
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl  309000 10000 8 92 "$XS" interp
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl  640000 10000 8 93 "$XS" interp
THREADS=4 bash $D/runs/tq.sh offgrid.jsonl 1593000 10000 8 94 "$XS" interp damp=0.5
echo OFFGRID_DONE
