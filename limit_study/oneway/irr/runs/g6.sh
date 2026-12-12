#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# n/d = 1001 with mix H and damping at d = 4000 (undamped, g4: 13.0 rows/element = 1.142x decodes 1 of 6)
D=$STUDY/oneway/irr
H="2:0.0923,3:0.3130,6:0.2552,8:0.1027,12:0.0429,16:0.0994,30:0.0635,50:0.0311"
export THREADS=3
bash $D/runs/q.sh g6.jsonl $H 4004000 4000 6 85 "13.0 12.4" giveup=300 iters=1500 damp=0.5
echo G6_DONE
