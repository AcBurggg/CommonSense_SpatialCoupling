#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the one-step chain as the actual chain (no comparison mode): BP, then only the erasure finish with ef_uni=1.
# Same batches as the first lines of cm1u.sh; the counts must equal the "one step" column there.
D=$STUDY/oneway/irr
export THREADS=2 ITERS=600 GIVEUP=100
bash $D/runs/tq.sh one_dense.jsonl 24000 10000 24 143 "1.030 1.024 1.018" interp fin=0 ge=0 ef=1 ef_uni=1
bash $D/runs/tq.sh one_dense.jsonl 30000 10000 24 145 "1.045 1.035 1.025" interp fin=0 ge=0 ef=1 ef_uni=1
echo ONE1_DONE
