#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
TW=$STUDY/twoway/archive
V=$TW/tune/verify
R=$V/vrun.sh
mkdir -p /tmp/cs/tune_verify/tune /tmp/cs/tune_verify/r3
g++ -O3 -march=native -std=c++17 -o /tmp/cs/tune_verify/tune/sim $TW/round3/sim.cpp -lpthread || exit 1
g++ -O3 -march=native -std=c++17 -o /tmp/cs/tune_verify/r3/sim $TW/round3/sim.cpp -lpthread || exit 1
BT=/tmp/cs/tune_verify/tune/sim; B3=/tmp/cs/tune_verify/r3/sim
SYM="n=100000 dA=1000 dB=1000 trials=8"
ASY="n=100000 dA=200 dB=2000 trials=8 max_rounds=40"
SSYM="n=20000 dA=200 dB=200 trials=64"
SASY="n=20000 dA=40 dB=400 trials=64 max_rounds=40"
FM="matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
for s in 31337 2718 555; do
  bash $R $B3 r3_sym $s $SYM $FM k=4 ratio=6.0 sw_alpha2=1.0
  bash $R $BT tune_sym_6.25 $s $SYM $FM k=4 ratio=6.25 sw_alpha=1.06 sw_alpha2=1.0
  bash $R $B3 r3_asy $s $ASY $FM k=4 ratio=5.5 sw_alpha2=0.8
  bash $R $BT tune_asy_5.25 $s $ASY $FM k=4 ratio=5.25 sw_alpha=1.06 sw_alpha2=0.85
  bash $R $BT tune_sym_rounds $s $SYM $FM k=4 ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05
  bash $R $BT cliff_asy_5.125 $s $ASY $FM k=4 ratio=5.125 sw_alpha=1.06 sw_alpha2=0.85
done
for s in 91 92; do
  OUT=$V/stress.jsonl bash $R $BT st_sym_6.25 $s $SSYM $FM k=4 ratio=6.25 sw_alpha=1.06 sw_alpha2=1.0
  OUT=$V/stress.jsonl bash $R $BT st_asy_5.25 $s $SASY $FM k=4 ratio=5.25 sw_alpha=1.06 sw_alpha2=0.85
  OUT=$V/stress.jsonl bash $R $B3 st_r3_sym $s $SSYM $FM k=4 ratio=6.0 sw_alpha2=1.0
  OUT=$V/stress.jsonl bash $R $BT st_sym_rounds $s $SSYM $FM k=4 ratio=6.25 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05
  OUT=$V/stress.jsonl bash $R $B3 st_r3_asy $s $SASY $FM k=4 ratio=5.5 sw_alpha2=0.8
  OUT=$V/stress.jsonl bash $R $BT st_asy_5.125 $s $SASY $FM k=4 ratio=5.125 sw_alpha=1.06 sw_alpha2=0.85
done
for s in 31337 2718 555; do
  bash $R $BT cliff_asy_5.0 $s $ASY $FM k=4 ratio=5.0 sw_alpha=1.06 sw_alpha2=0.85
done
echo ALLDONE
