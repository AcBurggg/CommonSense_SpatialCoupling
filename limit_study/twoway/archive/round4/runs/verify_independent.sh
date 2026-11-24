#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Independent check of limit_study/twoway/archive/round4 (stacked), on seeds no round-4 agent used.
cd $STUDY || exit 1
OUT=${OUT:-/tmp/verify_round4.jsonl}
: > "$OUT"
for N in round4 round3; do
  mkdir -p /tmp/cs/my_$N
  g++ -O3 -march=native -std=c++17 -o /tmp/cs/my_$N/sim twoway/$N/sim.cpp -lpthread || { echo "BUILD_FAIL $N"; exit 1; }
done
tag() { sed "s/^{/{\"tag\":\"$1\",/" >> "$OUT"; }

FM="matrix=uniform k=4 ctx=1 first=sw sethash=1 sw_list=10 sw_nodup=1 fp=sa commit_llr=1 sw_inc=0.03 decoder=bt bt_mode=2 sa_float=1 sw_dv=3 sw_f2=0.45 sw_fh=0.1 sw_dmax=12 sw_alpha=1.06 sw_dv2=4 sw_f2b=0.2 sw_fhb=0 sw_bp=2 sw_bp_iters=60 sw_bp_damp=0.3 r1clip=1 later_pool=1"
SYM="$FM ratio=6.125 sw_alpha2=1.0 bt_warm=0 float_prior=0.5"
SYM6="$FM ratio=6.25 bt_warm=0 float_prior=0.5 sa_float=0 sw_alpha=1.09 sw_alpha2=1.05"
ASYM="max_rounds=40 $FM kdist=4:0.5,5:0.5 bt_warm=1 ratio=4.5 sw_alpha=1.09 sw_alpha2=0.9"
ASYMR="max_rounds=40 $FM bt_warm=1 ratio=5.25 sw_alpha2=0.85"
R3SYM="$FM bt_warm=1 ratio=6.0 sw_alpha2=1.0"
R3ASYM="max_rounds=40 $FM bt_warm=1 ratio=5.5 sw_alpha2=0.8"
HON="honest=1 est=1 est_m=128 sw_dscale=1.1"

# 1) merge sanity: round4 binary on round3's exact stacked command (compare with verify_round3.jsonl stacked_sym seed 8675309)
/tmp/cs/my_round4/sim n=100000 dA=1000 dB=1000 trials=8 threads=6 seed=8675309 $R3SYM | tag r4bin_r3cmd_sym

# 2) fresh seeds
for SEED in 8675309 4242; do
  S="n=100000 dA=1000 dB=1000 trials=8 threads=6 seed=$SEED"
  AS="n=100000 dA=200 dB=2000 trials=8 threads=6 seed=$SEED"
  /tmp/cs/my_round4/sim $S $SYM   | tag r4_sym
  /tmp/cs/my_round4/sim $S $SYM6  | tag r4_sym6r
  /tmp/cs/my_round4/sim $AS $ASYM  | tag r4_asym
  /tmp/cs/my_round4/sim $AS $ASYMR | tag r4_asymr
  /tmp/cs/my_round4/sim $S $SYM $HON est_margin=1.15 abort_ratio=5.5 | tag r4_sym_honest
  /tmp/cs/my_round4/sim $AS $ASYM $HON est_margin=1.0 abort_ratio=3.75 | tag r4_asym_honest
  /tmp/cs/my_round4/sim $S $R3SYM $HON est_margin=1.15 abort_ratio=5.5 | tag r3pt_sym_honest
  /tmp/cs/my_round4/sim $AS $R3ASYM $HON est_margin=1.075 abort_ratio=4.5 | tag r3pt_asym_honest
done

# 3) stress at new seeds, round4 vs round3 points
for SEED in 11 12; do
  ST="n=20000 dA=200 dB=200 trials=64 threads=6 seed=$SEED"
  /tmp/cs/my_round4/sim $ST $SYM  | tag stress_r4_sym
  /tmp/cs/my_round3/sim $ST $R3SYM | tag stress_r3_sym
  /tmp/cs/my_round4/sim n=20000 dA=40 dB=400 trials=64 threads=6 seed=$SEED $ASYM | tag stress_r4_asym
done
echo DONE
