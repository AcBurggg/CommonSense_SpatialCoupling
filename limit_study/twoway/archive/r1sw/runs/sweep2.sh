#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# seed-1: refactored binary (clip=1 must equal sweep1), clip=2 (merge -2..-4 in r1), clip=3 (clip every Bob message)
D=$STUDY/twoway/archive/r1sw
bash $D/runs/build.sh >/dev/null || exit 1
mkdir -p /tmp/cs/r1sw_s2; cp /tmp/cs/r1sw/sim /tmp/cs/r1sw_s2/sim
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
S="n=100000 dA=1000 dB=1000 k=5 trials=8 threads=4 seed=1 matrix=uniform"
A="n=100000 dA=200 dB=2000 k=5 trials=8 threads=4 seed=1 matrix=uniform max_rounds=40"
r() { bash $D/runs/run.sh "$@" | python3 -I $D/show.py >> $D/runs/sweep2.log; }
r s2_sym50_clip1 r1sw_s2 $S ratio=5.0 $STK trace=1 r1clip=1
r s2_sym50_clip3 r1sw_s2 $S ratio=5.0 $STK trace=1 r1clip=3
r s2_sym50_clip2 r1sw_s2 $S ratio=5.0 $STK trace=1 r1clip=2
r s2_asym45_clip3 r1sw_s2 $A ratio=4.5 $STK trace=1 r1clip=3
r s2_asym45_clip2 r1sw_s2 $A ratio=4.5 $STK trace=1 r1clip=2
echo sweep2 done >> $D/runs/sweep2.log
