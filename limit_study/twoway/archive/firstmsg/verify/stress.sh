#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Robustness: small-scale stress of the ACTUAL chosen configs (sw_bp=2 + alpha2) vs combined_bt, fresh seeds,
# plus extra full-scale trials on seed 99. Appends to stress.jsonl.
SC=$STUDY/twoway/archive
V=$SC/firstmsg/verify
OUT=$V/stress.jsonl
B=/tmp/cs/fmverify
mkdir -p $B
[ -x $B/fm ] || g++ -O3 -march=native -std=c++17 -o $B/fm $SC/firstmsg/sim.cpp -lpthread
[ -x $B/cbt ] || g++ -O3 -march=native -std=c++17 -o $B/cbt $SC/combined_bt/sim.cpp -lpthread
run() { tag=$1; bin=$2; shift 2
  out=$($B/$bin "$@"); line=$(echo "$out" | sed "s/^{/{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",/")
  echo "$line" >> $OUT; echo "$tag $bin done"; }
STK="ctx=1 first=sw sethash=1 sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1"
NEW="ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
for s in 8 9; do
  SS="n=20000 dA=200 dB=200 trials=64 threads=4 seed=$s matrix=uniform"
  SA="n=20000 dA=40 dB=400 trials=64 threads=4 seed=$s matrix=uniform max_rounds=40"
  run st_sym_new_k4_r6.0  fm  $SS k=4 ratio=6.0 $NEW sw_alpha2=1.0
  run st_sym_cbt_k5_r5.0  cbt $SS k=5 ratio=5.0 $STK
  run st_asym_new_k4_r5.5 fm  $SA k=4 ratio=5.5 $NEW sw_alpha2=0.8
  run st_asym_cbt_k5_r4.5 cbt $SA k=5 ratio=4.5 $STK
done
S="n=100000 dA=1000 dB=1000 trials=16 threads=4 seed=99 matrix=uniform"
A="n=100000 dA=200 dB=2000 trials=16 threads=4 seed=99 matrix=uniform max_rounds=40"
run big_sym_new_k4_r6.0  fm  $S k=4 ratio=6.0 $NEW sw_alpha2=1.0 trace=1
run big_asym_new_k4_r5.5 fm  $A k=4 ratio=5.5 $NEW sw_alpha2=0.8 trace=1
run big_sym_cbt_k5_r5.0  cbt $S k=5 ratio=5.0 $STK trace=1
run big_asym_cbt_k5_r4.5 cbt $A k=5 ratio=4.5 $STK trace=1
# cliff neighbours on a fresh seed
S8="n=100000 dA=1000 dB=1000 trials=8 threads=4 seed=31337 matrix=uniform"
A8="n=100000 dA=200 dB=2000 trials=8 threads=4 seed=31337 matrix=uniform max_rounds=40"
run cliff_sym_new_k4_r5.5  fm $S8 k=4 ratio=5.5 $NEW sw_alpha2=1.1 trace=1
run cliff_asym_new_k4_r5.0 fm $A8 k=4 ratio=5.0 $NEW sw_alpha2=0.9 trace=1
echo ALLDONE
