#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# n/d = 1001 with mix H and BP damping (damp=0.5). Without damping (g3/g4): 13.6 rows/element (1.20x) decodes
# 10/24 and 20/48, 14.6 (1.29x) 24/24. The two-way Ethereum-shape runs (../../twoway/fpdf, batch eth3/eth5)
# showed that such "non-starts" are an oscillation of undamped flooding BP on rows with thousands of
# variables, not a property of the code.
D=$STUDY/oneway/irr
H="2:0.0923,3:0.3130,6:0.2552,8:0.1027,12:0.0429,16:0.0994,30:0.0635,50:0.0311"
export THREADS=3
bash $D/runs/q.sh g5.jsonl $H 1001000 1000 24 83 "13.6 12.9 12.4" giveup=300 iters=1500 damp=0.5
echo G5_DONE
