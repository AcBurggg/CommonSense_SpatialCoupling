#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# n/d = 1001 with mix H: where is the working point at d = 1000, and does a larger d help?
# (g3: 13.6 rows/element = 1.20x gives 10/24 with giveup=1000 and 20/48 with giveup=150: real stalls)
D=$STUDY/oneway/irr
H="2:0.0923,3:0.3130,6:0.2552,8:0.1027,12:0.0429,16:0.0994,30:0.0635,50:0.0311"
O="2:0.1001,3:0.3348,6:0.3130,8:0.0495,12:0.0720,16:0.1307"
bash $D/runs/q.sh g4.jsonl $H 1001000 1000 24 83 "14.6 15.6" giveup=300 iters=1500
bash $D/runs/q.sh g4.jsonl $O 1001000 1000 24 84 "14.6 15.6" giveup=300 iters=1500
bash $D/runs/q.sh g4.jsonl $H 4004000 4000 6 85 "13.0" giveup=300 iters=1500
echo G4_DONE
