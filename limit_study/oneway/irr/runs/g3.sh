#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# n/d = 1001 (limit 11.41 bits per unique element), mix H from the repaired LP with denser rows (DE threshold 11.91 = 1.044x).
# BP starts very slowly here (a row holds 760 elements, 0.76 unique ones on average): with the default
# giveup=150 it stops before the first hard decision changes (g3_giveup150.jsonl: 20/48 at 13.6, the others
# never started). Hence giveup=1000 iters=3000.
D=$STUDY/oneway/irr
H="2:0.0923,3:0.3130,6:0.2552,8:0.1027,12:0.0429,16:0.0994,30:0.0635,50:0.0311"
bash $D/runs/q.sh g3.jsonl $H 1001000 1000 24 81 "13.6 13.0" giveup=1000 iters=3000
bash $D/runs/q.sh g3.jsonl $H 4004000 4000 12 82 "12.8" topup=0.01 giveup=1000 iters=3000
echo G3_DONE
