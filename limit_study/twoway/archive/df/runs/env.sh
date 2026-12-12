#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# shared definitions for df/ scripts (source me)
ROOT=$STUDY
D=$ROOT/twoway/archive/df
BIN=/tmp/cs/df/sim
R4=/tmp/cs/df/sim_r4
mkdir -p /tmp/cs/df
build() {
  if [ ! -x $BIN ] || [ $D/sim.cpp -nt $BIN ]; then
    g++ -O3 -march=native -std=c++17 -o $BIN $D/sim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
  fi
  if [ ! -x $R4 ]; then
    g++ -O3 -march=native -std=c++17 -o $R4 $ROOT/twoway/archive/round4/sim.cpp -lpthread || { echo BUILD_FAIL_R4; exit 1; }
  fi
}
FM="matrix=uniform ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
# round4 stacked points (k=4 in FM's absence: k given explicitly)
SYM="n=100000 dA=1000 dB=1000 k=4 $FM ratio=6.125 sw_alpha2=1.0 bt_warm=0 float_prior=0.5"
ASYM="n=100000 dA=200 dB=2000 max_rounds=40 k=4 $FM kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9"
HSYM="honest=1 est=1 est_m=128 sw_dscale=1.1 est_margin=1.15 abort_ratio=5.5"
HASYM="honest=1 est=1 est_m=128 sw_dscale=1.1 est_margin=1.0 abort_ratio=3.75"
# run TAG OUT args... : appends one jsonl line with a "tag" field
run() {
  local tag=$1 out=$2; shift 2
  local line
  line=$($BIN "$@")
  echo "{\"tag\":\"$tag\",${line#\{}" >> $out
  echo "$tag $(echo "$line" | grep -o '"success":[0-9]*,"zero_residual":[0-9]*,"silent_errors":[0-9]*,"avg_rounds":[0-9.]*') KB=$(echo "$line" | grep -o '"avg_total_best_KB":[0-9.]*') $(echo "$line" | grep -o '"df_m2_KB":[0-9.]*,"df_m3_KB":[0-9.]*,"df_later_KB":[0-9.]*,"df_ver_KB":[0-9.]*,"df_msgs":[0-9.]*,"df_msgs_hist":\[[0-9,]*\]') $(echo "$line" | grep -o '"h_KB":[0-9.]*,"h_msgs":[0-9.]*')"
}
SYMDF="n=100000 dA=1000 dB=1000 $FM sw_alpha2=1.0 bt_warm=0 float_prior=0.5 k=3 ratio=10 sw_p0code=1 sw_alpha0=1.10 sw_alpha=1.20 sw_bp=3 df=1 df_bpw=1 df_k2=4 df_r2=7.0 df_sw_alpha=1.12 df_sw_alpha2=1.1"
ASYMDF="$ASYM sw_alpha=1.15 df=1 df_bpw=1 df_k2=4 df_r2=9 df_sw_alpha=1.3 df_sw_alpha2=1.3"
