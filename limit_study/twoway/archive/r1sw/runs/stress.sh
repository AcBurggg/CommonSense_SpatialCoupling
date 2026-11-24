#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# small-scale stress (n=20000, dA=dB=200, 64 trials) for r1clip, + joint-SW (r1sw) diagnostics on seed 1
D=$STUDY/twoway/archive/r1sw
bash $D/runs/build.sh check >/dev/null || exit 1
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
for s in 5 6; do
  S="n=20000 dA=200 dB=200 k=5 trials=64 threads=4 seed=$s matrix=uniform ratio=5.0"
  OUT=$D/runs/stress.jsonl bash $D/runs/run.sh stress_clip0 r1sw $S $STK | python3 -I $D/show.py >> $D/runs/stress.log
  OUT=$D/runs/stress.jsonl bash $D/runs/run.sh stress_clip1 r1sw $S $STK r1clip=1 | python3 -I $D/show.py >> $D/runs/stress.log
done
# joint SW of r1 (r1_only=1: stop after r1; full scale, seed 1, 2 trials)
F="n=100000 dA=1000 dB=1000 k=5 trials=2 threads=2 seed=1 matrix=uniform ratio=5.0 $STK r1sw=1 r1_only=1 r1_tries=40"
K=tag,success,avg_rounds,avg_r1sw_KB,avg_r1raw_KB,avg_r1_nacks,r1_fallbacks,avg_r1_genie_noise_KB,avg_r1_genie_set_KB,r1_H,r1_m0,r1_mfin,avg_r1_dope_KB
for a in 0.8 0.9 1.0 1.05 1.1; do
  OUT=$D/runs/jointsw.jsonl bash $D/runs/run.sh jsw_a$a r1sw $F r1_a=$a | python3 -I $D/show.py $K >> $D/runs/jointsw.log
done
for d in 0.8 0.9; do
  OUT=$D/runs/jointsw.jsonl bash $D/runs/run.sh jsw_dope${d}_a0.9 r1sw $F r1_dope=$d r1_a=0.9 | python3 -I $D/show.py $K >> $D/runs/jointsw.log
done
echo STRESS DONE >> $D/runs/stress.log
