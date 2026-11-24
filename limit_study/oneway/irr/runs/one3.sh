#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# the one step as the actual chain (one=1) on the remaining dense batches and the mid-rate batches of the
# chain comparison (cm1u.sh, cmu.sh); one1.sh has the first two dense batches. Made after the short list of
# the finishing step was carried out (NOTES_ERASURE.md section 9); osim prints on stderr how often the list
# was used and whether it ever disagreed with the true answer. Output: one_more.jsonl
D=$STUDY/oneway/irr
export THREADS=3 ITERS=600 GIVEUP=100
bash $D/runs/tq.sh one_more.jsonl  20000 10000 24 141 "1.030 1.020 1.012" interp one=1
bash $D/runs/tq.sh one_more.jsonl  21954 10000 24 142 "1.030 1.020 1.012" interp one=1
bash $D/runs/tq.sh one_more.jsonl  26345 10000 24 144 "1.045 1.035 1.025" interp one=1
bash $D/runs/tq.sh one_more.jsonl  50000 10000 16 98 "1.045 1.03" interp one=1
bash $D/runs/tq.sh one_more.jsonl 124000 10000 16 91 "1.045 1.03" interp one=1
bash $D/runs/tq.sh one_more.jsonl 309000 10000 16 92 "1.045 1.03" interp one=1
bash $D/runs/tq.sh one_more.jsonl 640000 10000 16 93 "1.045 1.03" interp one=1
echo ONE3_DONE
