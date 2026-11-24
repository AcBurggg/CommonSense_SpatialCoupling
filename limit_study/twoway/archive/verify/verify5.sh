#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"   # the limit_study folder, found from where this file is
# Independent re-runs (my seeds 9101-9104) of the numbers reported by the two round-5 agents.
# Output: verify5_cf.jsonl (in cf/), verify5_df.jsonl (here).
T=$STUDY/twoway/archive
# coarse-to-fine (cf2), frozen config
bash $T/cf/runs/hl.sh verify5_cf.jsonl sym1k_v      n=100000 a=1000 b=1000 trials=48 seed=9101
bash $T/cf/runs/hl.sh verify5_cf.jsonl a200_b2000_v n=100000 a=200 b=2000 trials=24 seed=9102
# decode-and-forward over the counting sketch (df/sim.cpp)
source $T/df/runs/env.sh
build
run sym_flat   $T/verify/verify5_df.jsonl $SYMDF df_sfold=1 trials=16 threads=3 seed=9103
run sym_honest $T/verify/verify5_df.jsonl $SYMDF df_sfold=1 $HSYM trials=16 threads=3 seed=9103
run asym_flat   $T/verify/verify5_df.jsonl $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40 trials=16 threads=3 seed=9104
run asym_honest $T/verify/verify5_df.jsonl $ASYMDF df_r2=7 df_sfold=1 df_hgf=1 df_max_msgs=40 $HASYM trials=16 threads=3 seed=9104
echo VERIFY5_DONE
