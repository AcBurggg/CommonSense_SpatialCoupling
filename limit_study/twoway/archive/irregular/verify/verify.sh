#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
V=$STUDY/twoway/archive/irregular/verify
R="bash $V/run.sh"
bash $V/build.sh
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4"
ASY="n=100000 dA=200 dB=2000 trials=8 threads=4 max_rounds=40"
SM="n=20000 dA=200 dB=200 trials=64 threads=4"
SMA="n=20000 dA=40 dB=400 trials=64 threads=4 max_rounds=40"
# phase 1: main fresh-seed comparison
for s in 31337 2718 555; do
  $R v_sym_bt irr $SYM seed=$s $BEST ratio=6.0 bt_warm=0 float_prior=0.5
  $R v_sym_r3 r3 $SYM seed=$s $BEST ratio=6.0
  $R v_asy_reg45 irr $ASY seed=$s $BEST ratio=4.5 sw_alpha2=0.8
  $R v_asy_m45 irr $ASY seed=$s $BEST ratio=4.5 sw_alpha2=0.8 kdist=4:0.5,5:0.5
  $R v_asy_r3 r3 $ASY seed=$s $BEST ratio=5.5 sw_alpha2=0.8
done
echo PHASE1DONE
# phase 2: stress at chosen sym point + round3 on same seeds; asym points
for s in 91 92; do
  $R vs_sym_bt irr $SM seed=$s $BEST ratio=6.0 bt_warm=0 float_prior=0.5
  $R vs_sym_r3 r3 $SM seed=$s $BEST ratio=6.0
  $R vs_asy_reg45 irr $SMA seed=$s $BEST ratio=4.5 sw_alpha2=0.8
  $R vs_asy_m45 irr $SMA seed=$s $BEST ratio=4.5 sw_alpha2=0.8 kdist=4:0.5,5:0.5
  $R vs_asy_r3 r3 $SMA seed=$s $BEST ratio=5.5 sw_alpha2=0.8
done
echo PHASE2DONE
# phase 3: repro of round3 from irr binary (flags off), and cliff checks
for s in 31337; do
  $R v_sym_r3_irrbin irr $SYM seed=$s $BEST ratio=6.0
  $R v_asy_r3_irrbin irr $ASY seed=$s $BEST ratio=5.5 sw_alpha2=0.8
done
for s in 31337 2718; do
  $R v_sym_bt_r575 irr $SYM seed=$s $BEST ratio=5.75 bt_warm=0 float_prior=0.5
  $R v_asy_reg425 irr $ASY seed=$s $BEST ratio=4.25 sw_alpha2=0.8
  $R v_asy_m45_r40 irr $ASY seed=$s $BEST ratio=4.0 sw_alpha2=0.8 kdist=4:0.5,5:0.5
done
for s in 91 92; do
  $R vs_sym_bt_r575 irr $SM seed=$s $BEST ratio=5.75 bt_warm=0 float_prior=0.5
  $R vs_sym_r3_r575 r3 $SM seed=$s $BEST ratio=5.75
  $R vs_asy_reg425 irr $SMA seed=$s $BEST ratio=4.25 sw_alpha2=0.8
done
echo ALLDONE
