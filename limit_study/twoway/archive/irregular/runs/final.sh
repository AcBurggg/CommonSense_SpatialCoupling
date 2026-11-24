#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Final evaluation (seeds 7, 13, 424242; 8 trials each) -> final.jsonl, from the final binary (sim = sim.cpp
# incl. kdist + rowsplit). Round3's best commands are run from this binary on the same seeds and compared
# with round3/final.jsonl (shared fields). Usage: final.sh repro | sym | asym
T=$STUDY/twoway/archive
D=$T/irregular
B=/tmp/cs/irregular
R="bash $D/runs/run.sh final.jsonl"
BEST="k=4 matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 sw_alpha2=1.0 r1clip=1 later_pool=1"
SYM="n=100000 dA=1000 dB=1000 trials=8 threads=4"
ASY="n=100000 dA=200 dB=2000 trials=8 threads=4 max_rounds=40"
case "$1" in
repro)
  g++ -O3 -march=native -std=c++17 -o $B/sim $D/sim.cpp -lpthread
  SM="n=20000 dA=200 dB=200 trials=8 threads=4 seed=1"
  SMA="n=20000 dA=40 dB=400 trials=8 threads=4 seed=1 max_rounds=40"
  bash $D/runs/run.sh repro.jsonl fin_small_sym_best sim $SM $BEST ratio=6.0
  bash $D/runs/run.sh repro.jsonl fin_small_asym_best sim $SMA $BEST ratio=5.5 sw_alpha2=0.8
  bash $D/runs/run.sh repro.jsonl fin_small_bp_default sim $SM k=5 ratio=7.0 decoder=bp
  bash $D/runs/run.sh repro.jsonl fin_small_mp_default sim $SM k=5 ratio=8.5 decoder=mp
  bash $D/runs/run.sh repro.jsonl fin_small_jd_k4 sim $SM k=4 ratio=6.0 decoder=jd fp=sa first=sw ctx=1 sethash=1 commit_llr=1 trace=1
  for t in small_sym_best small_asym_best small_bp_default small_mp_default small_jd_k4; do
    python3 $D/cmp.py $D/runs/repro.jsonl ${t}_r3 $D/runs/repro.jsonl fin_${t}
  done
  ;;
sym)
  for s in 7 13 424242; do
    $R r3_sym sim $SYM seed=$s $BEST ratio=6.0
    $R bt_sym sim $SYM seed=$s $BEST ratio=6.0 bt_warm=0 float_prior=0.5
    $R bt_sym_r6.25 sim $SYM seed=$s $BEST ratio=6.25 bt_warm=0
    $R irr_sym_m4c5 sim $SYM seed=$s $BEST ratio=6.0 bt_warm=0 float_prior=0.5 kdist=4:0.9,5:0.1
  done
  ;;
asym)
  for s in 7 13 424242; do
    $R r3_asym sim $ASY seed=$s $BEST ratio=5.5 sw_alpha2=0.8
    $R irr_asym_m45_r4.5 sim $ASY seed=$s $BEST ratio=4.5 sw_alpha2=0.8 kdist=4:0.5,5:0.5
    $R irr_asym_m4c5_r4.5 sim $ASY seed=$s $BEST ratio=4.5 sw_alpha2=0.8 kdist=4:0.9,5:0.1
    $R reg_asym_r4.5 sim $ASY seed=$s $BEST ratio=4.5 sw_alpha2=0.8
  done
  ;;
esac
echo FINALDONE $1
