#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
T=$STUDY/twoway/archive
V=$T/honest/verify
D=/tmp/cs/honest_verify
mkdir -p $D
OUT=$V/results.jsonl
build() {
  [ -x $D/sim ] || g++ -O3 -march=native -std=c++17 -o $D/sim $T/honest/sim.cpp -lpthread
  [ -x $D/r3 ] || g++ -O3 -march=native -std=c++17 -o $D/r3 $T/round3/sim.cpp -lpthread
}
build
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
SYM="n=100000 dA=1000 dB=1000 $FM ratio=6.0 sw_alpha2=1.0 r1clip=1 later_pool=1"
ASY="n=100000 dA=200 dB=2000 max_rounds=40 $FM ratio=5.5 sw_alpha2=0.8 r1clip=1 later_pool=1"
HSYM="honest=1 est=1 est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1"
HASY="honest=1 est=1 est_m=128 est_margin=1.025 abort_ratio=4.5 sw_dscale=1.1"
run() { tag=$1; seed=$2; bin=$3; shift 3; build; r=$($D/$bin "$@" seed=$seed 2>/dev/null | tail -1); [ -z "$r" ] && r=null; echo "{\"tag\":\"$tag\",\"seed\":$seed,\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $OUT; echo "$tag $seed $bin done $(date +%T)"; }
P=8; TH=4
case "$1" in
main)
for s in 31337 2718 555; do
  run h_sym $s sim $SYM trials=$P threads=$TH $HSYM
  run h_asy $s sim $ASY trials=$P threads=$TH $HASY
  run r3bin_sym $s r3 $SYM trials=$P threads=$TH
  run r3bin_asy $s r3 $ASY trials=$P threads=$TH
  run off_sym $s sim $SYM trials=$P threads=$TH
  run off_asy $s sim $ASY trials=$P threads=$TH
  run or_sym $s sim $SYM trials=$P threads=$TH honest=1 est=0
  run or_asy $s sim $ASY trials=$P threads=$TH honest=1 est=0
done
for s in 91 92; do
  run st_h_sym $s sim $SYM n=20000 dA=200 dB=200 trials=64 threads=$TH $HSYM
  run st_r3_sym $s r3 $SYM n=20000 dA=200 dB=200 trials=64 threads=$TH
  run st_h_asy $s sim $ASY n=20000 dA=40 dB=400 trials=64 threads=$TH $HASY
  run st_r3_asy $s r3 $ASY n=20000 dA=40 dB=400 trials=64 threads=$TH
done
echo MAINDONE ;;
robust)
for s in 31337 2718 555; do
  run rb_sym_m110 $s sim $SYM trials=$P threads=$TH honest=1 est=1 est_m=128 est_margin=1.10 abort_ratio=5.5 sw_dscale=1.1
  run rb_sym_r575 $s sim $SYM ratio=5.75 trials=$P threads=$TH $HSYM
  run rb_asy_m100 $s sim $ASY trials=$P threads=$TH honest=1 est=1 est_m=128 est_margin=1.0 abort_ratio=4.5 sw_dscale=1.1
done
echo ROBUSTDONE ;;
esac
