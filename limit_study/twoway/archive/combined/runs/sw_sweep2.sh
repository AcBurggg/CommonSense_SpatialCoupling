#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# SW sweep 2: with the local list decoder (sw_list), on the tuning seed 1001 (48 instances per case)
D=$STUDY/twoway/archive/combined
bash $D/runs/build.sh >/dev/null || exit 1
export OUT=$D/runs/sw_sweep.jsonl
SWP="decoder=bp first=sw sw_dv=3 sw_f2=0.4 sw_fh=0.1 sw_dmax=10 sw_only=1 trials=48 threads=6 seed=1001"
g() { bash $D/runs/run.sh swgrid2 combined "$@" | grep -o '"ratio":[^,]*\|"dA":[^,]*\|"avg_rounds[^,]*\|"avg_first_KB[^,]*\|"sw_inc_plane[^,]*\|"sw_fail[^,]*\|avg_sw_list_rescues[^,]*' | tr '\n' ' '; echo " | $*" | sed 's/n=100000.*seed=1001//'; }
for case in "n=100000 dA=1000 dB=1000 k=5 ratio=7.5" "n=100000 dA=200 dB=2000 k=5 ratio=5.0"; do
  for extra in "sw_list=0" "sw_list=10" "sw_list=10 sw_list_thr=2" "sw_list=10 sw_clamp=15" "sw_list=10 sw_inc=0.03" "sw_list=10 sw_alpha=1.12" "sw_list=10 sw_alpha=1.16" "sw_list=10 sw_alpha2=1.8" "sw_list=10 sw_alpha=1.12 sw_alpha2=1.8" "sw_list=10 sw_alpha=1.16 sw_alpha2=1.8 sw_inc=0.03"; do
    g $case $SWP sw_alpha=1.08 sw_alpha2=1.5 sw_inc=0.01 $extra
  done
done
