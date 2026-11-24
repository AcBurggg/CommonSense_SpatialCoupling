#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# flags off == round3/sim.cpp: same configs from both binaries (small scale, seed 1) -> repro.jsonl
D=$STUDY/twoway/archive/irregular
R="bash $D/runs/run.sh repro.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SM="n=20000 dA=200 dB=200 trials=8 threads=4 seed=1"
SMA="n=20000 dA=40 dB=400 trials=8 threads=4 seed=1 max_rounds=40"
for b in r3 sim; do
  $R small_sym_best_$b $b $SM $BEST ratio=6.0
  $R small_asym_best_$b $b $SMA $BEST ratio=5.5 sw_alpha2=0.8
  $R small_bp_default_$b $b $SM k=5 ratio=7.0 decoder=bp
  $R small_mp_default_$b $b $SM k=5 ratio=8.5 decoder=mp
  $R small_jd_k4_$b $b $SM k=4 ratio=6.0 decoder=jd fp=sa first=sw ctx=1 sethash=1 commit_llr=1 trace=1
done
for t in small_sym_best small_asym_best small_bp_default small_mp_default small_jd_k4; do
  python3 $D/cmp.py $D/runs/repro.jsonl ${t}_r3 $D/runs/repro.jsonl ${t}_sim
done
