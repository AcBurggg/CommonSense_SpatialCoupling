#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# shared definitions for round4 scripts (source it)
T=$STUDY/twoway/archive
R4=$T/round4
B=/tmp/cs/round4
{ [ -x $B/sim ] && [ -x $B/r3 ] && [ -x $B/irr ] && [ -x $B/hon ]; } || bash $R4/runs/build.sh > /dev/null
FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
# round3 best (bt_warm=1, float_prior default 0.3)
R3SYM="n=100000 dA=1000 dB=1000 $FM bt_warm=1 ratio=6.0 sw_alpha2=1.0"
R3ASY="n=100000 dA=200 dB=2000 max_rounds=40 $FM bt_warm=1 ratio=5.5 sw_alpha2=0.8"
# small-scale stress geometry
SSYM="n=20000 dA=200 dB=200"
SASY="n=20000 dA=40 dB=400 max_rounds=40"
# honest operating points (honest/NOTES.md, tuned there on seed 1)
HSYM="honest=1 est=1 est_m=128 est_margin=1.15 abort_ratio=5.5 sw_dscale=1.1"
HASY="honest=1 est=1 est_m=128 est_margin=1.025 abort_ratio=4.5 sw_dscale=1.1"
TH=${TH:-4}
# run FILE TAG BIN args... : appends {"tag","bin","args","res"} to $R4/FILE
run() { f=$1; tag=$2; bin=$3; shift 3; r=$($B/$bin threads=$TH "$@" 2>/dev/null | tail -1); [ -z "$r" ] && r='{"error":1}'; echo "{\"tag\":\"$tag\",\"bin\":\"$bin\",\"args\":\"$*\",\"res\":$r}" >> $R4/runs/$f; echo "$tag $bin done $(date +%T)"; }
