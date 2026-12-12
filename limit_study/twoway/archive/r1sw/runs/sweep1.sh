#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1 tuning sweep for r1clip -> explore.jsonl
D=$STUDY/twoway/archive/r1sw
bash $D/runs/build.sh check >/dev/null || exit 1
cp /tmp/cs/r1sw/sim /tmp/cs/r1sw/sim_sweep1; mkdir -p /tmp/cs/r1sw_s1; cp /tmp/cs/r1sw/sim /tmp/cs/r1sw_s1/sim
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=1 matrix=uniform"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=1 matrix=uniform max_rounds=40"
r() { bash $D/runs/run.sh "$@" | python3 -I $D/show.py >> $D/runs/sweep1.log; }
r s1_sym50_clip0 r1sw_s1 $S ratio=5.0 $STK trace=1
r s1_sym50_clip1 r1sw_s1 $S ratio=5.0 $STK trace=1 r1clip=1
r s1_asym45_clip0 r1sw_s1 $A ratio=4.5 $STK trace=1
r s1_asym45_clip1 r1sw_s1 $A ratio=4.5 $STK trace=1 r1clip=1
r s1_sym475_clip1 r1sw_s1 $S ratio=4.75 $STK trace=1 r1clip=1
r s1_sym55_clip1 r1sw_s1 $S ratio=5.5 $STK trace=1 r1clip=1
r s1_asym50_clip1 r1sw_s1 $A ratio=5.0 $STK trace=1 r1clip=1
r s1_asym40_clip1 r1sw_s1 $A ratio=4.0 $STK trace=1 r1clip=1
echo sweep1 done >> $D/runs/sweep1.log
