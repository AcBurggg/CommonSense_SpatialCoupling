#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# quick paper-scale check (n=1M) on one fresh seed, 4 trials: oracle-d honest accounting (also gives round3 view) and fully honest PHSYM
T=$STUDY/twoway/archive
V=$T/honest/verify
D=/tmp/cs/honest_verify
OUT=$V/results.jsonl
[ -x $D/sim ] || g++ -O3 -march=native -std=c++17 -o $D/sim $T/honest/sim.cpp -lpthread
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 bt_warm=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3"
PSYM="n=1000000 dA=10000 dB=10000 $FM ratio=6.0 sw_alpha2=1.0 r1clip=1 later_pool=1"
run() { tag=$1; seed=$2; bin=$3; shift 3; r=$($D/$bin "$@" seed=$seed 2>/dev/null | tail -1); [ -z "$r" ] && r=null; echo "{\"tag\":\"$tag\",\"seed\":$seed,\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $OUT; echo "$tag $seed $bin done $(date +%T)"; }
run p_h_sym 31337 sim $PSYM trials=4 threads=4 honest=1 est=1 est_m=512 est_margin=1.06 abort_ratio=5.5 sw_dscale=1.05
run p_or_sym 31337 sim $PSYM trials=4 threads=4 honest=1 est=0
echo PAPERDONE
